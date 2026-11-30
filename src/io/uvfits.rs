// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

//! Module for writing the uvfits file format.

use std::{
    borrow::Cow,
    ffi::CString,
    os::raw::c_char,
    path::{Path, PathBuf},
};

use erfa::{aliases::eraGst06a, constants::ERFA_DJM0};
use fitsio::errors::check_status as fits_check_status;
use fitsio_sys;
use itertools::{izip, Itertools};
use log::trace;

use super::{
    error::{BadArrayShape, IOError, UvfitsWriteError},
    VisWrite,
};
use crate::{
    average_chunk_f64,
    constants::VEL_C,
    convention::{PolConvention, UvwFrame, VisUnits},
    hifitime::{Duration, Epoch, Unit},
    ndarray::{ArrayView3, Axis},
    num_complex::Complex,
    precession::{get_lmst, precess_time_in_frame},
    HADec, History, Jones, LatLngHeight, RADec, VisContext, XyzGeodetic, UVW,
};

const NUM_FLOATS_PER_POL: usize = 3;
const GROUP_PARAMS: [&str; 7] = ["UU", "VV", "WW", "BASELINE", "DATE", "DATE", "INTTIM"];

/// From a `hifitime` [`Epoch`], get a formatted date string with the hours,
/// minutes and seconds set to 0.
fn get_truncated_date_string(epoch: Epoch) -> String {
    let (year, month, day, _, _, _, _) = epoch.to_gregorian_utc();
    format!("{year}-{month:02}-{day:02}T00:00:00.0")
}

/// The time a file is being written: now, or the unix time in the
/// `SOURCE_DATE_EPOCH` environment variable (see
/// <https://reproducible-builds.org/docs/source-date-epoch/>) if it is set, so
/// that files can be written reproducibly.
fn creation_epoch() -> Epoch {
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0.0, |d| d.as_secs_f64());
    let source_date_epoch = std::env::var("SOURCE_DATE_EPOCH").ok();
    Epoch::from_unix_seconds(creation_unix_seconds(source_date_epoch.as_deref(), now))
}

/// The unix time to record as a file's creation time: `source_date_epoch`
/// (the value of the environment variable, if set) when it is a number,
/// otherwise `now`.
fn creation_unix_seconds(source_date_epoch: Option<&str>, now: f64) -> f64 {
    match source_date_epoch.map(|s| s.trim().parse::<f64>()) {
        Some(Ok(unix_s)) => unix_s,
        _ => now,
    }
}

/// The `DATE` (FITS standard, "YYYY-MM-DDThh:mm:ss" in UTC) and `DATE-MAP`
/// (AIPS 117, "YYYY-MM-DD") strings for a file written at `epoch`.
fn get_creation_date_strings(epoch: Epoch) -> (String, String) {
    let (year, month, day, hour, minute, second, _) = epoch.to_gregorian_utc();
    (
        format!("{year}-{month:02}-{day:02}T{hour:02}:{minute:02}:{second:02}"),
        format!("{year}-{month:02}-{day:02}"),
    )
}

/// IAT - UTC (a.k.a. TAI - UTC) in seconds, i.e. the accumulated leap
/// seconds, for the AIPS AN `IATUTC` keyword. AIPS 117 says `IATUTC` applies
/// at `RDATE`, which we write as `epoch`'s UTC date at midnight, so the value
/// is taken there. Leap seconds are only inserted at the end of a UTC day, so
/// it holds for the whole date. (Evaluating `epoch` itself would not be
/// safe: hifitime switches to the new value ~TAI-UTC seconds before the leap
/// second.) Before 1972 this is SOFA's fractional offset. UTC is undefined
/// before 1960; 0 is written there.
fn iat_minus_utc_s(epoch: Epoch) -> f64 {
    let (year, month, day, _, _, _, _) = epoch.to_gregorian_utc();
    Epoch::from_gregorian_utc_at_midnight(year, month, day)
        .leap_seconds(false)
        .unwrap_or(0.0)
}

/// Helper function to convert strings into pointers of C strings.
fn rust_strings_to_c_strings<T: AsRef<str>>(
    strings: &[T],
) -> Result<Vec<*mut c_char>, std::ffi::NulError> {
    let mut c_strings = Vec::with_capacity(strings.len());
    for s in strings {
        let rust_str = s.as_ref();
        let c_str = CString::new(rust_str)?;
        c_strings.push(c_str.into_raw());
    }
    Ok(c_strings)
}

fn deallocate_rust_c_strings(c_string_ptrs: Vec<*mut c_char>) {
    unsafe {
        for ptr in c_string_ptrs {
            drop(CString::from_raw(ptr));
        }
    }
}

/// Encode a baseline into the uvfits format.
///
/// Uses the encoding defined in AIPS Memo 117:
/// `bl = ant1 * 256 + ant2` (antenna indices are 1-based).
/// This standard encoding supports antenna indices 1–255 only; the maximum
/// representable value is `255 * 256 + 255 = 65535`.
///
/// Applies the miriad extension when `ant2 > 255`:
/// `bl = ant1 * 2048 + ant2 + 65536` (values ≥ 65536), which handles indices
/// up to 2048. Note: AIPS 117 does **not** define this extension — it is a
/// widely adopted de-facto standard introduced by the MIRIAD software.
///
/// # Warning
///
/// **Do not use this function when any antenna index exceeds 255.**
/// Because `ant2 ≤ 255` baselines are standard-encoded (< 65536) while
/// `ant2 > 255` baselines are miriad-encoded (≥ 65536), the resulting file
/// contains mixed encodings. Readers such as pyuvdata determine the decoding
/// convention from the *maximum* baseline value across the whole file; mixing
/// encodings causes those readers to mis-decode the standard-encoded rows.
/// Use [`encode_uvfits_baseline_miriad`] for every baseline when any antenna
/// index exceeds 255.
///
/// Antenna indices start at 1.
/// Shamelessly copied from the RTS, originally written by Randall Wayth.
pub const fn encode_uvfits_baseline(ant1: usize, ant2: usize) -> usize {
    encode_uvfits_baseline_inner(ant1, ant2, false)
}

/// Encode a baseline using the miriad convention regardless of antenna index.
///
/// Always uses `bl = ant1 * 2048 + ant2 + 65536` (values are always ≥ 65536),
/// which is the miriad extension to AIPS Memo 117 for arrays with more than 255
/// antennas (up to 2048). This is **not** defined by AIPS 117 itself; it is a
/// widely adopted de-facto standard.
///
/// This function must be used for **every** baseline in a file when the array
/// has more than 255 antennas. Readers such as pyuvdata choose the decoding
/// scheme for the entire file from its maximum baseline value:
/// - `max_bl < 65536` → AIPS 117 standard decoding (`ant2 = bl % 256`)
/// - `max_bl ≥ 65536` → miriad decoding (`ant2 = (bl − 65536) % 2048`)
///
/// Applying miriad encoding to all baselines keeps the whole file in one
/// consistent scheme and guarantees correct round-trip decoding.
///
/// Antenna indices start at 1.
pub const fn encode_uvfits_baseline_miriad(ant1: usize, ant2: usize) -> usize {
    encode_uvfits_baseline_inner(ant1, ant2, true)
}

/// Internal implementation shared by [`encode_uvfits_baseline`] and
/// [`encode_uvfits_baseline_miriad`].
///
/// When `use_miriad` is `true`, or when `ant2 > 255`, the miriad convention is
/// used: `bl = ant1 * 2048 + ant2 + 65536` (always ≥ 65536).
/// Otherwise the AIPS 117 standard convention is used: `bl = ant1 * 256 + ant2`
/// (≤ 65535 for valid 1-based indices). Antenna indices start at 1.
const fn encode_uvfits_baseline_inner(ant1: usize, ant2: usize, use_miriad: bool) -> usize {
    if use_miriad || ant2 > 255 {
        ant1 * 2048 + ant2 + 65_536
    } else {
        ant1 * 256 + ant2
    }
}

/// Decode a uvfits baseline into the antennas that formed it. Antenna indices
/// start at 1.
#[allow(dead_code)]
pub const fn decode_uvfits_baseline(bl: usize) -> (usize, usize) {
    if bl <= 65_535 {
        let ant2 = bl % 256;
        let ant1 = (bl - ant2) / 256;
        (ant1, ant2)
    } else {
        let ant2 = (bl - 65_536) % 2048;
        let ant1 = (bl - ant2 - 65_536) / 2048;
        (ant1, ant2)
    }
}

/// A helper struct to write out a uvfits file.
///
/// Note: only a single contiguous spectral window is supported.
pub struct UvfitsWriter {
    /// The path to the uvfits file.
    path: PathBuf,

    /// The FITS file pointer.
    fptr: *mut fitsio_sys::fitsfile,

    /// A buffer for writing visibilities. Make sure it's private and only one
    /// thread can use it at a time (which should be the case as Rust won't let
    /// you mutably borrow more than once). By keeping this buffer tied to the
    /// struct, we avoid allocating every time we want to write out
    /// visibilities, and we only need to grow the buffer when it needs to be
    /// grown (hopefully only once).
    buffer: Vec<f32>,

    /// The number of uvfits rows. This is equal to `num_timesteps` *
    /// `num_baselines`.
    total_num_rows: usize,

    /// The number of uvfits rows that have currently been written.
    current_num_rows: usize,

    /// The center frequency of the center fine channel of the spectral
    /// window being written to this file. \[Hz\]
    ///
    /// This is used in both the reference frequency (`FREQ`) in the antenna HDU,
    /// and the center reference value of the frequency axis (`CRVAL4`) in the
    /// visibility hdu.
    centre_freq: f64,

    /// A `hifitime` [`Epoch`] struct associated with the first timestep of the
    /// data.
    start_epoch: Epoch,

    /// The [`RADec`] where this observation is phased to
    phase_centre: RADec,

    /// Array Position [Latitude (radians), Longitude (radians), Height (m)]
    array_pos: LatLngHeight,

    /// Names of the antennas.
    antenna_names: Vec<String>,

    /// The *unprecessed* positions of the antennas. The writing code will
    /// precess these positions to J2000 for each timestep.
    antenna_positions: Vec<XyzGeodetic>,

    /// UT1 - UTC, a.k.a. DUT1. We assume that this value is suitable for all
    /// timesteps being written; this is pretty sensible, because the value
    /// should change very slowly (a few milliseconds over ~5 days?).
    dut1: Duration,

    /// The time resolution \[seconds\].
    time_res: Option<f64>,

    /// Are we going to write out precessed UVWs?
    precess_uvws: bool,

    /// How the visibilities' Stokes parameters map onto XX, XY, YX, YY;
    /// recorded natively in the `AIPS AN` table (`POLAA`/`POLAB`) and in the
    /// `POLCONV` header keyword (the latter only for calibrated
    /// visibilities, see `vis_units`).
    pol_convention: PolConvention,

    /// The units of the visibilities; recorded in the `BUNIT` header keyword
    /// when they are calibrated.
    vis_units: VisUnits,

    /// The frame the UVWs are computed in; recorded in the `marlu_uvw_frame`
    /// header keyword. uvfits baselines are always written antenna1 -
    /// antenna2 (as AIPS and pyuvdata read them), so the visibilities of a
    /// frame with the other sign are written conjugated.
    uvw_frame: UvwFrame,

    /// If true, all baselines are encoded with the miriad convention
    /// (`ant1 * 2048 + ant2 + 65536`). This must be set when the array has
    /// more than 255 antennas so that readers (e.g. pyuvdata) that infer the
    /// encoding from the maximum baseline value see a consistent scheme.
    use_miriad_baselines: bool,

    /// The number of timesteps in the file.
    num_timesteps: usize,

    /// The number of fine channels in the file.
    num_chans: usize,

    /// Which antennas are flagged, if the caller said. See
    /// [`UvfitsWriter::with_antenna_flags`].
    antenna_flags: Option<Vec<bool>>,

    /// Which fine channels are flagged throughout the file, if the caller
    /// said. See [`UvfitsWriter::with_chan_flags`].
    chan_flags: Option<Vec<bool>>,
}

impl UvfitsWriter {
    /// Create a new uvfits file at the specified path.
    ///
    /// This will destroy any existing uvfits file at that path.
    ///
    /// If you have a
    /// [`mwalib::CorrelatorContext`](https://docs.rs/mwalib/latest/mwalib/struct.CorrelatorContext.html),
    /// then it would be more
    /// convenient to use the `from_mwalib` method.
    ///
    /// `num_timesteps`, `num_baselines` and `num_chans` are the number of
    /// timesteps, baselines and channels in this uvfits file respectively. This
    /// is counted after averaging.
    ///
    /// `start_epoch` is a [`hifitime::Epoch`] at the start of the first scan,
    /// and can be calculated from GPS Time using the hifitime library, e.g.
    ///
    /// ```rust
    /// # use marlu::hifitime;
    /// use hifitime::Epoch;
    /// let first_gps_time = 1196175296.0;
    /// let start_epoch = Epoch::from_gpst_seconds(first_gps_time);
    /// ```
    ///
    /// `time_resolution` is an optional [`hifitime::Duration`] that specifies
    /// the time resolution of *all* incoming visibilities. If specified, it is
    /// used as the `INTTIM` group parameter, otherwise no `INTTIM` is written.
    ///
    /// The primary header also gets two keys that are not part of the uvfits
    /// standard, so that a reader need not read every row to find them:
    /// `NSCANS`, the number of timesteps (`num_timesteps`), and, when
    /// `time_resolution` is given, `INTTIME`, its length in seconds. Every
    /// timestep has `num_baselines` rows, so timestep `i` (from zero) is rows
    /// `i * num_baselines` to `(i + 1) * num_baselines`, and its centroid is
    /// the first row's `DATE` plus `i * INTTIME`.
    ///
    /// `centre_freq_hz` is center frequency of the center fine channel of the
    /// spectral window being written to this file. \[Hz\]
    ///
    /// `centre_freq_chan` is the index (from zero) of the center frequency of
    /// the center fine channel of the spectral window being written to this
    /// file.
    ///
    /// `phase_centre` is a [`RADec`] of the observation's phase center, used to
    /// populate the `OBSRA` and `OBSDEC` keys.
    ///
    /// `obs_name` an optional name for the object under observation. Used to
    /// populate the `OBJECT` keys.
    ///
    /// # Errors
    ///
    /// Will return an [`UvfitsWriteError`] if:
    /// - there is an existing file at `path` which cannot be removed.
    /// - a fits operation fails.
    ///
    /// TODO: reduce number of arguments.
    #[allow(clippy::too_many_arguments)]
    pub fn new<T: AsRef<Path>>(
        path: T,
        num_timesteps: usize,
        num_baselines: usize,
        num_chans: usize,
        start_epoch: Epoch,
        time_resolution: Option<Duration>,
        fine_chan_width_hz: f64,
        centre_freq_hz: f64,
        centre_freq_chan: usize,
        phase_centre: RADec,
        obs_name: Option<&str>,
        array_pos: LatLngHeight,
        antenna_names: Vec<String>,
        antenna_positions: Vec<XyzGeodetic>,
        dut1: Duration,
        precess_uvws: bool,
        history: Option<&History>,
    ) -> Result<UvfitsWriter, UvfitsWriteError> {
        let path = path.as_ref();
        // Delete any file that already exists.
        if path.exists() {
            trace!("file {} exists, deleting", path.display());
            std::fs::remove_file(path)?;
        }

        // Create a new fits file.
        let mut status = 0;
        let c_path = CString::new(path.to_str().unwrap())?;
        let mut fptr = std::ptr::null_mut();
        trace!("initialising fits file with fitsio_sys ({:?})", path);
        unsafe {
            // ffinit = fits_create_file
            fitsio_sys::ffinit(
                &mut fptr,       /* O - FITS file pointer                   */
                c_path.as_ptr(), /* I - name of file to create              */
                &mut status,     /* IO - error status                       */
            );
        }
        fits_check_status(status)?;

        // Initialise the group header. Copied from cotter. -32 means FLOAT_IMG.
        let num_group_params = GROUP_PARAMS.len() - if time_resolution.is_some() { 0 } else { 1 };
        let mut naxes = [0, NUM_FLOATS_PER_POL as i64, 4, num_chans as i64, 1, 1];
        let total_num_rows = num_timesteps * num_baselines;
        assert!(
            total_num_rows > 0,
            "num_timesteps * num_baselines must be > 0"
        );
        trace!("setting group params in fits file ({:?})", path);
        unsafe {
            // ffphpr = fits_write_grphdr
            fitsio_sys::ffphpr(
                fptr,                    /* I - FITS file pointer                        */
                1,                       /* I - does file conform to FITS standard? 1/0  */
                -32,                     /* I - number of bits per data value pixel      */
                naxes.len() as _,        /* I - number of axes in the data array         */
                naxes.as_mut_ptr(),      /* I - length of each data axis                 */
                num_group_params as i64, /* I - number of group parameters (usually 0)   */
                total_num_rows as i64,   /* I - number of random groups (usually 1 or 0) */
                1,                       /* I - may FITS file have extensions?           */
                &mut status,             /* IO - error status                            */
            );
        }
        fits_check_status(status)?;

        fits_write_double(fptr, "BSCALE", 1.0, None)?;

        // Set header names and scales.
        let mut pzero_date_set = false;
        for (i, &param) in GROUP_PARAMS.iter().enumerate() {
            let i = i + 1;
            match param {
                "DATE" => {
                    fits_write_string(fptr, &format!("PTYPE{i}"), param, None)?;
                    fits_write_double(fptr, &format!("PSCAL{i}"), 1.0, None)?;
                    // Don't set the PZERO for the second date.
                    if pzero_date_set {
                        fits_write_double(fptr, &format!("PZERO{i}"), 0.0, None)?;
                    } else {
                        // Set the zero level for the DATE column.
                        fits_write_double(
                            fptr,
                            &format!("PZERO{i}"),
                            start_epoch.to_jde_utc_days().floor() + 0.5,
                            None,
                        )?;
                        pzero_date_set = true;
                    }
                }
                "INTTIM" => {
                    if time_resolution.is_some() {
                        fits_write_string(fptr, &format!("PTYPE{i}"), param, None)?;
                        fits_write_double(fptr, &format!("PSCAL{i}"), 1.0, None)?;
                        fits_write_double(fptr, &format!("PZERO{i}"), 0.0, None)?;
                    }
                }
                _ => {
                    fits_write_string(fptr, &format!("PTYPE{i}"), param, None)?;
                    fits_write_double(fptr, &format!("PSCAL{i}"), 1.0, None)?;
                    fits_write_double(fptr, &format!("PZERO{i}"), 0.0, None)?;
                }
            }
        }
        fits_write_string(
            fptr,
            "DATE-OBS",
            &get_truncated_date_string(start_epoch),
            None,
        )?;

        // When this file was written, which can't otherwise be known once the
        // file has been copied between filesystems. `DATE` is the FITS
        // standard's keyword for when an HDU was created, `DATE-MAP` is AIPS
        // 117's "date of last processing".
        let (date, date_map) = get_creation_date_strings(creation_epoch());
        for (key, value, comment) in [
            ("DATE", &date, "UTC time this file was written"),
            ("DATE-MAP", &date_map, "UTC date this file was written"),
        ] {
            fits_write_string(fptr, key, value, Some(comment))?;
        }

        // The number of timesteps and their length are not uvfits keywords,
        // but without them a reader has to read the DATE (and INTTIM) of
        // every row to learn either. The names are the metafits' (and for
        // NSCANS, the mwaf's). With the first row's DATE they give every
        // timestamp of the file.
        let nscans_comment = Some("number of timesteps in this file");
        fits_write_int(fptr, "NSCANS", num_timesteps as i64, nscans_comment)?;
        if let Some(time_resolution) = time_resolution {
            let inttime_s = time_resolution.to_seconds();
            let inttime_comment = Some("[s] integration time of each timestep");
            fits_write_double(fptr, "INTTIME", inttime_s, inttime_comment)?;
        }

        // Dimensions.
        fits_write_string(fptr, "CTYPE2", "COMPLEX", None)?;
        fits_write_double(fptr, "CRVAL2", 1.0, None)?;
        fits_write_double(fptr, "CRPIX2", 1.0, None)?;
        fits_write_double(fptr, "CDELT2", 1.0, None)?;

        // Linearly polarised.
        fits_write_string(fptr, "CTYPE3", "STOKES", None)?;
        fits_write_int(fptr, "CRVAL3", -5, None)?;
        fits_write_int(fptr, "CDELT3", -1, None)?;
        fits_write_double(fptr, "CRPIX3", 1.0, None)?;

        fits_write_string(fptr, "CTYPE4", "FREQ", None)?;
        fits_write_double(fptr, "CRVAL4", centre_freq_hz, None)?;
        fits_write_double(fptr, "CDELT4", fine_chan_width_hz, None)?;
        fits_write_int(fptr, "CRPIX4", centre_freq_chan as i64 + 1, None)?;

        fits_write_string(fptr, "CTYPE5", "RA", None)?;
        fits_write_double(fptr, "CRVAL5", phase_centre.ra.to_degrees(), None)?;
        fits_write_int(fptr, "CDELT5", 1, None)?;
        fits_write_int(fptr, "CRPIX5", 1, None)?;

        fits_write_string(fptr, "CTYPE6", "DEC", None)?;
        fits_write_double(fptr, "CRVAL6", phase_centre.dec.to_degrees(), None)?;
        fits_write_int(fptr, "CDELT6", 1, None)?;
        fits_write_int(fptr, "CRPIX6", 1, None)?;

        fits_write_double(fptr, "OBSRA", phase_centre.ra.to_degrees(), None)?;
        fits_write_double(fptr, "OBSDEC", phase_centre.dec.to_degrees(), None)?;
        fits_write_double(fptr, "EPOCH", 2000.0, None)?;

        fits_write_string(fptr, "OBJECT", obs_name.unwrap_or("Undefined"), None)?;
        fits_write_string(fptr, "TELESCOP", "MWA", None)?;
        fits_write_string(fptr, "INSTRUME", "MWA", None)?;

        // This is apparently required...
        fits_write_history(fptr, "AIPS WTSCAL =  1.0")?;

        // Add in version information
        let software = match history {
            Some(History {
                application: Some(app),
                ..
            }) => (*app).to_string(),
            _ => format!("{} v{}", env!("CARGO_PKG_NAME"), env!("CARGO_PKG_VERSION")),
        };

        match history {
            Some(history) => {
                for comment in &history.as_comments() {
                    fits_write_comment(fptr, comment)?;
                }
            }
            None => {
                fits_write_comment(fptr, &format!("Created by {software}",))?;
            }
        };

        fits_write_string(fptr, "SOFTWARE", &software, None)?;
        fits_write_string(
            fptr,
            "GITLABEL",
            &format!("v{}", env!("CARGO_PKG_VERSION")),
            None,
        )?;

        let mut writer = UvfitsWriter {
            path: path.to_path_buf(),
            fptr,
            buffer: vec![],
            total_num_rows,
            current_num_rows: 0,
            centre_freq: centre_freq_hz,
            start_epoch,
            phase_centre,
            array_pos,
            use_miriad_baselines: antenna_names.len() > 255,
            antenna_names,
            antenna_positions,
            dut1,
            time_res: time_resolution.map(|r| r.to_seconds()),
            precess_uvws,
            pol_convention: PolConvention::default(),
            uvw_frame: UvwFrame::default(),
            vis_units: VisUnits::default(),
            num_timesteps,
            num_chans,
            antenna_flags: None,
            chan_flags: None,
        };
        writer.write_convention_keys()?;
        Ok(writer)
    }

    /// Set the conventions the visibilities follow. The default is the MWA's
    /// (`PolConvention::MWA`, `UvwFrame::Hyperdrive`). Call before writing
    /// the antenna table.
    pub fn with_conventions(
        mut self,
        pol_convention: PolConvention,
        uvw_frame: UvwFrame,
    ) -> Result<Self, UvfitsWriteError> {
        self.pol_convention = pol_convention;
        self.uvw_frame = uvw_frame;
        self.write_convention_keys()?;
        Ok(self)
    }

    /// Set the units of the visibilities. The default is
    /// [`VisUnits::Uncalib`], for which no `BUNIT` is written (readers take a
    /// uvfits file without one as uncalibrated) and no `POLCONV` either: a
    /// Stokes convention only means something for calibrated visibilities,
    /// and pyuvdata refuses a file that has `POLCONV` without a calibrated
    /// `BUNIT`. Call before writing the antenna table.
    pub fn with_vis_units(mut self, vis_units: VisUnits) -> Result<Self, UvfitsWriteError> {
        self.vis_units = vis_units;
        self.write_convention_keys()?;
        Ok(self)
    }

    /// Record the beamformer delays of the observation in the `DELAYS` key of
    /// the primary header, in the form the MWA metafits has them (comma
    /// separated, one per dipole). pyuvdata copies the same key from the
    /// metafits into the uvfits files it writes. It is not a uvfits standard
    /// key; readers that don't know it ignore it. Call before writing
    /// visibilities.
    pub fn with_delays(self, delays: &[u32]) -> Result<Self, UvfitsWriteError> {
        let delays = delays.iter().join(",");
        let comment = "beamformer delays, as in the metafits";
        fits_write_long_string(self.fptr, "DELAYS", &delays, comment)?;
        Ok(self)
    }

    /// Record the receiver channel numbers of the coarse channels in this
    /// file in the `CHANNELS` key of the primary header (comma separated, as
    /// in the MWA metafits), and the middle one in `CENTCHAN`. These should
    /// be the coarse channels of this file, which can be fewer than the
    /// observation's. Neither is a uvfits standard key; readers that don't
    /// know them ignore them. Call before writing visibilities.
    pub fn with_coarse_chans(self, coarse_chans: &[usize]) -> Result<Self, UvfitsWriteError> {
        let channels = coarse_chans.iter().join(",");
        let comment = "receiver channel numbers in this file";
        fits_write_long_string(self.fptr, "CHANNELS", &channels, comment)?;
        if let Some(&centre) = coarse_chans.get(coarse_chans.len() / 2) {
            let comment = Some("centre receiver channel number");
            fits_write_int(self.fptr, "CENTCHAN", centre as i64, comment)?;
        }
        Ok(self)
    }

    /// Say which antennas are flagged, one flag per antenna in the order of
    /// the antenna names. Each flagged antenna becomes a row of an `AIPS FG`
    /// table (AIPS Memo 117, section 4.5) written after the antenna table,
    /// so that a reader can tell a flagged antenna from one whose every
    /// sample happens to be flagged. The table is written even if no antenna
    /// is flagged.
    ///
    /// # Errors
    ///
    /// Will return an [`UvfitsWriteError`] if there is not one flag per
    /// antenna.
    pub fn with_antenna_flags(
        mut self,
        antenna_flags: Vec<bool>,
    ) -> Result<Self, UvfitsWriteError> {
        let expected = self.antenna_names.len();
        check_flag_count(
            "antenna_flags",
            "UvfitsWriter::with_antenna_flags",
            expected,
            &antenna_flags,
        )?;
        self.antenna_flags = Some(antenna_flags);
        Ok(self)
    }

    /// Say which fine channels are flagged for the whole file, one flag per
    /// channel of the file. Each run of flagged channels becomes a row of an
    /// `AIPS FG` table (AIPS Memo 117, section 4.5) written after the antenna
    /// table. The table is written even if no channel is flagged.
    ///
    /// # Errors
    ///
    /// Will return an [`UvfitsWriteError`] if there is not one flag per
    /// channel.
    pub fn with_chan_flags(mut self, chan_flags: Vec<bool>) -> Result<Self, UvfitsWriteError> {
        check_flag_count(
            "chan_flags",
            "UvfitsWriter::with_chan_flags",
            self.num_chans,
            &chan_flags,
        )?;
        self.chan_flags = Some(chan_flags);
        Ok(self)
    }

    /// The rows of the `AIPS FG` table: the `ANTS` pair, the `CHANS` range
    /// and the `REASON` of each. Antenna and channel numbers start at 1, and
    /// a zero means "all".
    fn flag_table_rows(&self) -> Vec<([i32; 2], [i32; 2], &'static str)> {
        let mut rows = vec![];
        let antenna_flags = self.antenna_flags.iter().flatten();
        for (ant, _) in antenna_flags.enumerate().filter(|(_, &flag)| flag) {
            rows.push(([ant as i32 + 1, 0], [0, 0], "flagged antenna"));
        }
        // One row per run of flagged channels. The extra `false` ends a run
        // that reaches the last channel.
        let chan_flags = self.chan_flags.iter().flatten().chain([false].iter());
        let mut run_start = None;
        for (chan, &flag) in chan_flags.enumerate() {
            match (run_start, flag) {
                (None, true) => run_start = Some(chan),
                (Some(start), false) => {
                    rows.push(([0, 0], [start as i32 + 1, chan as i32], "flagged channel"));
                    run_start = None;
                }
                _ => (),
            }
        }
        rows
    }

    /// The `TIME RANGE` of every row of the `AIPS FG` table, in days from
    /// midnight on the reference date. AIPS takes these numbers literally, so
    /// they must span the file: one timestep either side of it when the time
    /// resolution is known, and otherwise a range no file can exceed.
    fn flag_table_time_range(&self) -> [f32; 2] {
        let start_days = self.start_epoch.to_mjd_utc_days().fract();
        match self.time_res {
            Some(time_res) => {
                let step_days = time_res / 86400.0;
                let end_days = start_days + step_days * (self.num_timesteps as f64 + 1.0);
                [(start_days - step_days) as f32, end_days as f32]
            }
            None => [-1e6, 1e6],
        }
    }

    /// Write the `AIPS FG` flag table (AIPS Memo 117, section 4.5) after the
    /// current HDU, if [`UvfitsWriter::with_antenna_flags`] or
    /// [`UvfitsWriter::with_chan_flags`] was used. Every row applies to all
    /// sources, subarrays, frequency setups, spectral windows and
    /// polarisations, for the whole file.
    fn write_uvfits_flag_table(&mut self) -> Result<(), UvfitsWriteError> {
        if self.antenna_flags.is_none() && self.chan_flags.is_none() {
            return Ok(());
        }

        let col_names = [
            "SOURCE",
            "SUBARRAY",
            "FREQ ID",
            "ANTS",
            "TIME RANGE",
            "IFS",
            "CHANS",
            "PFLAGS",
            "REASON",
        ];
        let col_formats = ["1J", "1J", "1J", "2J", "2E", "2J", "2J", "4X", "24A"];
        let col_units = ["", "", "", "", "DAYS", "", "", "", ""];
        let mut c_col_names = rust_strings_to_c_strings(&col_names)?;
        let mut c_col_formats = rust_strings_to_c_strings(&col_formats)?;
        let mut c_col_units = rust_strings_to_c_strings(&col_units)?;
        let extname = CString::new("AIPS FG")?;

        let mut status = 0;
        unsafe {
            // ffcrtb = fits_create_tbl. BINARY_TBL is 2. The new table follows
            // the current HDU and becomes the current HDU.
            fitsio_sys::ffcrtb(
                self.fptr,                  /* I - FITS file pointer                        */
                2,                          /* I - type of table to create                  */
                0,                          /* I - number of rows in the table              */
                9,                          /* I - number of columns in the table           */
                c_col_names.as_mut_ptr(),   /* I - name of each column                      */
                c_col_formats.as_mut_ptr(), /* I - value of TFORMn keyword for each column  */
                c_col_units.as_mut_ptr(),   /* I - value of TUNITn keyword for each column  */
                extname.as_ptr(),           /* I - value of EXTNAME keyword, if any         */
                &mut status,                /* IO - error status                            */
            );
        }
        fits_check_status(status)?;
        deallocate_rust_c_strings(c_col_names);
        deallocate_rust_c_strings(c_col_formats);
        deallocate_rust_c_strings(c_col_units);
        fits_write_int(self.fptr, "EXTVER", 1, Some("Version number of table"))?;

        let mut time_range = self.flag_table_time_range();
        for (row, (mut ants, mut chans, reason)) in self.flag_table_rows().into_iter().enumerate() {
            let row = row as i64 + 1;
            // A source, subarray or frequency setup of zero or less, and a
            // spectral window range of zeros, mean "all".
            let (mut all, mut all_ifs, mut all_pols) = (0, [0, 0], [1; 4]);
            let reason = CString::new(reason)?.into_raw();
            // cfitsio does nothing in a call given a non-zero status, so the
            // status only needs checking once.
            unsafe {
                // ffpclk, ffpcle, ffpclx, ffpcls = fits_write_col_{int,flt,bit,str}.
                // The arguments after the file pointer are the column, the
                // row, the first element (or bit), the number of elements (or
                // bits), and the values.
                fitsio_sys::ffpclk(self.fptr, 1, row, 1, 1, &mut all, &mut status);
                fitsio_sys::ffpclk(self.fptr, 2, row, 1, 1, &mut all, &mut status);
                fitsio_sys::ffpclk(self.fptr, 3, row, 1, 1, &mut all, &mut status);
                fitsio_sys::ffpclk(self.fptr, 4, row, 1, 2, ants.as_mut_ptr(), &mut status);
                fitsio_sys::ffpcle(
                    self.fptr,
                    5,
                    row,
                    1,
                    2,
                    time_range.as_mut_ptr(),
                    &mut status,
                );
                fitsio_sys::ffpclk(self.fptr, 6, row, 1, 2, all_ifs.as_mut_ptr(), &mut status);
                fitsio_sys::ffpclk(self.fptr, 7, row, 1, 2, chans.as_mut_ptr(), &mut status);
                fitsio_sys::ffpclx(self.fptr, 8, row, 1, 4, all_pols.as_mut_ptr(), &mut status);
                fitsio_sys::ffpcls(self.fptr, 9, row, 1, 1, [reason].as_mut_ptr(), &mut status);
                drop(CString::from_raw(reason));
            }
            fits_check_status(status)?;
        }
        Ok(())
    }

    /// Write (or update) the convention keywords of the primary header:
    /// `marlu_uvw_frame` (longer than 8 characters, so cfitsio writes it as
    /// HIERARCH) always, and, only when the visibilities are calibrated,
    /// `BUNIT` and `POLCONV` ("avg" or "sum"; the keyword pyuvdata reads and
    /// writes). The X orientation is only in the `AIPS AN` table's
    /// `POLAA`/`POLAB`, as pyuvdata has it.
    fn write_convention_keys(&mut self) -> Result<(), UvfitsWriteError> {
        if self.vis_units.is_calibrated() {
            fits_write_string(
                self.fptr,
                "BUNIT",
                &self.vis_units.to_string(),
                Some("units of the visibilities"),
            )?;
            fits_write_string(
                self.fptr,
                "POLCONV",
                &self.pol_convention.stokes.to_string(),
                Some("Stokes I = (XX+YY)/2 (avg) or XX+YY (sum)"),
            )?;
        } else {
            fits_delete_key(self.fptr, "BUNIT")?;
            fits_delete_key(self.fptr, "POLCONV")?;
        }
        fits_write_string(
            self.fptr,
            "marlu_uvw_frame",
            &self.uvw_frame.to_string(),
            Some("frame and baseline sign of UU/VV/WW"),
        )?;
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    pub fn from_marlu<T: AsRef<Path>>(
        path: T,
        vis_ctx: &VisContext,
        array_pos: LatLngHeight,
        phase_centre: RADec,
        dut1: Duration,
        obs_name: Option<&str>,
        antenna_names: Vec<String>,
        antenna_positions: Vec<XyzGeodetic>,
        precess_uvws: bool,
        history: Option<&History>,
    ) -> Result<UvfitsWriter, UvfitsWriteError> {
        let avg_freqs_hz: Vec<f64> = vis_ctx.avg_frequencies_hz();
        let avg_centre_chan = avg_freqs_hz.len() / 2;
        let avg_centre_freq_hz = avg_freqs_hz[avg_centre_chan];

        Self::new(
            path,
            vis_ctx.num_avg_timesteps(),
            vis_ctx.sel_baselines.len(),
            vis_ctx.num_avg_chans(),
            vis_ctx.start_timestamp,
            Some(vis_ctx.avg_int_time()),
            vis_ctx.avg_freq_resolution_hz(),
            avg_centre_freq_hz,
            avg_centre_chan,
            phase_centre,
            obs_name,
            array_pos,
            antenna_names,
            antenna_positions,
            dut1,
            precess_uvws,
            history,
        )
    }

    /// Write the antenna table to a uvfits file, then close the file. Nothing
    /// more can be written with this [`UvfitsWriter`] afterwards, and
    /// [`UvfitsWriter::close`] must not be called on it (the file is already
    /// closed, so that would return an error).
    ///
    /// All of the visibility rows promised to [`UvfitsWriter::new`] must have
    /// been written first.
    ///
    /// `Self` must have only have a single HDU when this function is called
    /// (true when using methods only provided by `Self`).
    ///
    /// Derived from cotter.
    ///
    /// # Errors
    ///
    /// Will return an [`UvfitsWriteError`] if a fits operation fails.
    pub fn write_uvfits_antenna_table(&mut self) -> Result<(), UvfitsWriteError> {
        // Feed position angles in degrees, as AIPS AN POLAA/POLAB record them.
        let [pol_a_rad, pol_b_rad] = self.pol_convention.feed_angles_rad();
        let mut pol_a_deg = pol_a_rad.to_degrees() as f32;
        let mut pol_b_deg = pol_b_rad.to_degrees() as f32;
        if self.current_num_rows != self.total_num_rows {
            return Err(UvfitsWriteError::NotEnoughRowsWritten {
                current: self.current_num_rows,
                total: self.total_num_rows,
            });
        }

        // Stuff that a uvfits file always expects?
        let col_names = [
            "ANNAME", "STABXYZ", "NOSTA", "MNTSTA", "STAXOF", "POLTYA", "POLAA", "POLCALA",
            "POLTYB", "POLAB", "POLCALB",
        ];
        let col_formats = [
            "8A", "3D", "1J", "1J", "1E", "1A", "1E", "3E", "1A", "1E", "3E",
        ];
        let col_units = [
            "", "METERS", "", "", "METERS", "", "DEGREES", "", "", "DEGREES", "",
        ];
        let mut c_col_names = rust_strings_to_c_strings(&col_names)?;
        let mut c_col_formats = rust_strings_to_c_strings(&col_formats)?;
        let mut c_col_units = rust_strings_to_c_strings(&col_units)?;
        let extname = CString::new("AIPS AN")?;

        // ffcrtb creates a new binary table in a new HDU. This should be the second
        // HDU, so there should only be one HDU before this function is called.
        let mut status = 0;
        unsafe {
            // ffcrtb = fits_create_tbl. BINARY_TBL is 2.
            fitsio_sys::ffcrtb(
                self.fptr,                  /* I - FITS file pointer                        */
                2,                          /* I - type of table to create                  */
                0,                          /* I - number of rows in the table              */
                11,                         /* I - number of columns in the table           */
                c_col_names.as_mut_ptr(),   /* I - name of each column                      */
                c_col_formats.as_mut_ptr(), /* I - value of TFORMn keyword for each column  */
                c_col_units.as_mut_ptr(),   /* I - value of TUNITn keyword for each column  */
                extname.as_ptr(),           /* I - value of EXTNAME keyword, if any         */
                &mut status,                /* IO - error status                            */
            );
        }
        fits_check_status(status)?;
        deallocate_rust_c_strings(c_col_names);
        deallocate_rust_c_strings(c_col_formats);
        deallocate_rust_c_strings(c_col_units);

        // Open the newly-created HDU.
        unsafe {
            // ffmahd = fits_movabs_hdu
            fitsio_sys::ffmahd(
                self.fptr,            /* I - FITS file pointer             */
                2,                    /* I - number of the HDU to move to  */
                std::ptr::null_mut(), /* O - type of extension, 0, 1, or 2 */
                &mut status,          /* IO - error status                 */
            );
        }
        fits_check_status(status)?;

        let array_xyz = self.array_pos.to_geocentric_wgs84();

        fits_write_double(self.fptr, "ARRAYX", array_xyz.x, None)?;
        fits_write_double(self.fptr, "ARRAYY", array_xyz.y, None)?;
        fits_write_double(self.fptr, "ARRAYZ", array_xyz.z, None)?;

        fits_write_double(self.fptr, "FREQ", self.centre_freq, None)?;

        // Antenna position reference frame
        fits_write_string(self.fptr, "FRAME", "ITRF", None)?;

        // Get the Greenwich apparent sidereal time from ERFA.
        let mjd = self.start_epoch.to_mjd_utc_days();
        let gst = eraGst06a(ERFA_DJM0, mjd.floor(), ERFA_DJM0, mjd.floor()).to_degrees();
        fits_write_double(self.fptr, "GSTIA0", gst, None)?;
        fits_write_double(self.fptr, "DEGPDY", 3.60985e2, None)?; // Earth's rotation rate

        let date_truncated = get_truncated_date_string(self.start_epoch);
        fits_write_string(self.fptr, "RDATE", &date_truncated, None)?;

        fits_write_double(self.fptr, "POLARX", 0.0, None)?;
        fits_write_double(self.fptr, "POLARY", 0.0, None)?;
        fits_write_double(
            self.fptr,
            "UT1UTC",
            self.dut1.to_seconds(),
            Some("UT1 - UTC, a.k.a. DUT1"),
        )?;
        fits_write_double(self.fptr, "DATUTC", 0.0, None)?;

        // AIPS 117 calls this TIMESYS, but Cotter calls in TIMSYS, so we do both.
        fits_write_string(self.fptr, "TIMSYS", "UTC", None)?;
        fits_write_string(self.fptr, "TIMESYS", "UTC", None)?;
        fits_write_string(self.fptr, "ARRNAM", "MWA", None)?;
        fits_write_int(self.fptr, "NUMORB", 0, None)?; // number of orbital parameters in table
        fits_write_int(self.fptr, "NOPCAL", 3, None)?; // Nr pol calibration values / IF(N_pcal)
        fits_write_int(self.fptr, "FREQID", -1, None)?; // Frequency setup number
        fits_write_double(
            self.fptr,
            "IATUTC",
            iat_minus_utc_s(self.start_epoch),
            Some("IAT - UTC (sec), i.e. leap seconds at RDATE"),
        )?;

        // -> EXTVER
        // ---> in AIPS117:
        // -----> on page 12, it's "Subarray number", type I
        // -----> on page 84 onwards, all examples say "Version number of table"
        // ---> in pyuvdata is 1, presumably since we're only writing a single
        //   AIPS_AN version and someone assumed it was 1 indexed
        // ---> @derwentx: I'm pretty sure the wrong description was pasted into
        // EXTVER, and it's incorrectly being used as subarray number, when it
        // should just be the version number of the table.
        fits_write_int(self.fptr, "EXTVER", 1, None)?;

        // -> NO_IF - Number IFs (nIF)
        // ---> in AIPS117: The value of the NO IF keyword shall specify the number of spectral
        //  windows (IFs) in the data set. In the antenna file, this controls the dimension of the
        //  polarization calibration value column.
        // ---> in Cotter, this is not used.
        // ---> since we can only deal with one spectral window at the moment,
        //  this is fixed at 1, but this would change in
        //  https://github.com/MWATelescope/Birli/issues/13
        fits_write_int(self.fptr, "NO_IF", 1, None)?;

        // Assume the station coordinates are "right handed".
        fits_write_string(self.fptr, "XYZHAND", "RIGHT", None)?;

        // Write to the table row by row.
        let mut x_c_str = CString::new("X")?.into_raw();
        let mut y_c_str = CString::new("Y")?.into_raw();
        for (i, (pos, name)) in self
            .antenna_positions
            .iter()
            .zip_eq(self.antenna_names.iter())
            .enumerate()
        {
            let row = i as i64 + 1;
            unsafe {
                // ANNAME. ffpcls = fits_write_col_str
                let mut c_antenna_name = CString::new(name.as_str())?.into_raw();
                fitsio_sys::ffpcls(
                    self.fptr,           /* I - FITS file pointer                       */
                    1,                   /* I - number of column to write (1 = 1st col) */
                    row,                 /* I - first row to write (1 = 1st row)        */
                    1,                   /* I - first vector element to write (1 = 1st) */
                    1,                   /* I - number of strings to write              */
                    &mut c_antenna_name, /* I - array of pointers to strings            */
                    &mut status,         /* IO - error status                           */
                );
                fits_check_status(status)?;
                drop(CString::from_raw(c_antenna_name));

                let mut c_xyz = [pos.x, pos.y, pos.z];
                // STABXYZ. ffpcld = fits_write_col_dbl
                fitsio_sys::ffpcld(
                    self.fptr,          /* I - FITS file pointer                       */
                    2,                  /* I - number of column to write (1 = 1st col) */
                    row,                /* I - first row to write (1 = 1st row)        */
                    1,                  /* I - first vector element to write (1 = 1st) */
                    3,                  /* I - number of values to write               */
                    c_xyz.as_mut_ptr(), /* I - array of values to write                */
                    &mut status,        /* IO - error status                           */
                );
                fits_check_status(status)?;

                // NOSTA. ffpclk = fits_write_col_int
                fitsio_sys::ffpclk(
                    self.fptr,         /* I - FITS file pointer                       */
                    3,                 /* I - number of column to write (1 = 1st col) */
                    row,               /* I - first row to write (1 = 1st row)        */
                    1,                 /* I - first vector element to write (1 = 1st) */
                    1,                 /* I - number of values to write               */
                    &mut (row as i32), /* I - array of values to write                */
                    &mut status,       /* IO - error status                           */
                );
                fits_check_status(status)?;

                // MNTSTA: 6 is a phased (aperture) array, whose POLAA/POLAB
                // are measured from north (pyuvdata's "phased"; 0, alt-az,
                // would measure them from the parallactic angle).
                fitsio_sys::ffpclk(
                    self.fptr,   /* I - FITS file pointer                       */
                    4,           /* I - number of column to write (1 = 1st col) */
                    row,         /* I - first row to write (1 = 1st row)        */
                    1,           /* I - first vector element to write (1 = 1st) */
                    1,           /* I - number of values to write               */
                    &mut 6,      /* I - array of values to write                */
                    &mut status, /* IO - error status                           */
                );
                fits_check_status(status)?;

                // No row 5?
                // POLTYA
                fitsio_sys::ffpcls(
                    self.fptr,    /* I - FITS file pointer                       */
                    6,            /* I - number of column to write (1 = 1st col) */
                    row,          /* I - first row to write (1 = 1st row)        */
                    1,            /* I - first vector element to write (1 = 1st) */
                    1,            /* I - number of strings to write              */
                    &mut x_c_str, /* I - array of pointers to strings            */
                    &mut status,  /* IO - error status                           */
                );
                fits_check_status(status)?;

                // POLAA. ffpcle = fits_write_col_flt
                fitsio_sys::ffpcle(
                    self.fptr,      /* I - FITS file pointer                       */
                    7,              /* I - number of column to write (1 = 1st col) */
                    row,            /* I - first row to write (1 = 1st row)        */
                    1,              /* I - first vector element to write (1 = 1st) */
                    1,              /* I - number of values to write               */
                    &mut pol_a_deg, /* I - array of values to write             */
                    &mut status,    /* IO - error status                        */
                );
                fits_check_status(status)?;

                // POL calA
                fitsio_sys::ffpcle(
                    self.fptr,   /* I - FITS file pointer                       */
                    8,           /* I - number of column to write (1 = 1st col) */
                    row,         /* I - first row to write (1 = 1st row)        */
                    1,           /* I - first vector element to write (1 = 1st) */
                    1,           /* I - number of values to write               */
                    &mut 0.0,    /* I - array of values to write                */
                    &mut status, /* IO - error status                           */
                );
                fits_check_status(status)?;

                // POLTYB
                fitsio_sys::ffpcls(
                    self.fptr,    /* I - FITS file pointer                       */
                    9,            /* I - number of column to write (1 = 1st col) */
                    row,          /* I - first row to write (1 = 1st row)        */
                    1,            /* I - first vector element to write (1 = 1st) */
                    1,            /* I - number of strings to write              */
                    &mut y_c_str, /* I - array of pointers to strings            */
                    &mut status,  /* IO - error status                           */
                );
                fits_check_status(status)?;

                // POLAB.
                fitsio_sys::ffpcle(
                    self.fptr,      /* I - FITS file pointer                       */
                    10,             /* I - number of column to write (1 = 1st col) */
                    row,            /* I - first row to write (1 = 1st row)        */
                    1,              /* I - first vector element to write (1 = 1st) */
                    1,              /* I - number of values to write               */
                    &mut pol_b_deg, /* I - array of values to write             */
                    &mut status,    /* IO - error status                        */
                );
                fits_check_status(status)?;

                // POL calB
                fitsio_sys::ffpcle(
                    self.fptr,   /* I - FITS file pointer                       */
                    11,          /* I - number of column to write (1 = 1st col) */
                    row,         /* I - first row to write (1 = 1st row)        */
                    1,           /* I - first vector element to write (1 = 1st) */
                    1,           /* I - number of values to write               */
                    &mut 0.0,    /* I - array of values to write                */
                    &mut status, /* IO - error status                           */
                );
                fits_check_status(status)?;
            }
        }

        // Drop some C strings.
        unsafe {
            drop(CString::from_raw(x_c_str));
            drop(CString::from_raw(y_c_str));
        }

        self.write_uvfits_flag_table()?;

        // Close the fits file.
        trace!("closing fits file ({})", self.path.display());
        let mut status = 0;
        unsafe {
            // ffclos = fits_close_file
            fitsio_sys::ffclos(self.fptr, &mut status);
        }
        fits_check_status(status)?;

        Ok(())
    }

    /// Write a visibility row into the uvfits file.
    ///
    /// `tile_index1` and `tile_index2` are expected to be zero indexed; they
    /// are made into the one-indexed uvfits convention by this function.
    ///
    /// # Errors
    ///
    /// Will return an [`UvfitsWriteError`] if a fits operation fails.
    ///
    /// TODO: Remove this function.
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    #[cfg(all(test, feature = "mwalib"))]
    fn write_vis_row(
        &mut self,
        uvw: UVW,
        tile_index1: usize,
        tile_index2: usize,
        epoch: Epoch,
        vis: &[f32],
    ) -> Result<(), UvfitsWriteError> {
        if self.current_num_rows + 1 > self.total_num_rows {
            return Err(UvfitsWriteError::BadRowNum {
                row_num: self.current_num_rows,
                num_rows: self.total_num_rows,
            });
        }

        // Ensure our buffer can hold all the group params.
        let num_group_params = GROUP_PARAMS.len() - if self.time_res.is_some() { 0 } else { 1 };
        self.buffer.resize(num_group_params, 0.0);
        // Get the group param indices.
        let mut i_u = None;
        let mut i_v = None;
        let mut i_w = None;
        let mut i_baseline = None;
        let mut i_date1 = None;
        let mut i_date2 = None;
        let mut seen_inttim = false;
        for (i, &param) in GROUP_PARAMS.iter().enumerate() {
            if param == "INTTIM" {
                seen_inttim = true;
                if let Some(time_res) = self.time_res {
                    // This only needs to be set once, as it's constant.
                    self.buffer[i] = time_res as f32;
                }
            } else {
                let i = if seen_inttim && self.time_res.is_none() {
                    i - 1
                } else {
                    i
                };
                match param {
                    "UU" => i_u = Some(i),
                    "VV" => i_v = Some(i),
                    "WW" => i_w = Some(i),
                    "BASELINE" => i_baseline = Some(i),
                    "DATE" => {
                        if i_date1.is_none() {
                            i_date1 = Some(i);
                        } else {
                            i_date2 = Some(i);
                        }
                    }
                    other => panic!("Tried to match against unexpected group param '{other}'"),
                }
                // Signal to the compiler that all these indices fit in the
                // buffer.
                assert!(self.buffer.len() >= i);
            }
        }
        let i_u = i_u.expect("is set");
        let i_v = i_v.expect("is set");
        let i_w = i_w.expect("is set");
        let i_baseline = i_baseline.expect("is set");
        let i_date1 = i_date1.expect("is set");
        let i_date2 = i_date2.expect("is set");

        let jd_trunc = Epoch::from_jde_utc(self.start_epoch.to_jde_utc_days().floor() + 0.5);
        let jd_frac = epoch - jd_trunc;
        let jd_frac_f32 = jd_frac.to_unit(Unit::Day) as f32;
        let jd_remainder_f32 =
            (jd_frac - Duration::from_days(jd_frac_f32 as f64)).to_unit(Unit::Day) as f32;

        self.buffer[i_u] = uvw.u as f32;
        self.buffer[i_v] = uvw.v as f32;
        self.buffer[i_w] = uvw.w as f32;
        self.buffer[i_baseline] = if self.use_miriad_baselines {
            encode_uvfits_baseline_miriad(tile_index1 + 1, tile_index2 + 1)
        } else {
            encode_uvfits_baseline(tile_index1 + 1, tile_index2 + 1)
        } as f32;
        self.buffer[i_date1] = jd_frac_f32;
        self.buffer[i_date2] = jd_remainder_f32;

        self.buffer.extend_from_slice(vis);

        Self::write_vis_row_inner(self.fptr, &mut self.current_num_rows, &mut self.buffer)?;

        self.buffer.clear();
        Ok(())
    }

    #[inline(always)]
    fn write_vis_row_inner(
        fptr: *mut fitsio_sys::fitsfile,
        current_num_rows: &mut usize,
        vis: &mut [f32],
    ) -> Result<(), fitsio::errors::Error> {
        let mut status = 0;
        unsafe {
            // ffpgpe = fits_write_grppar_flt
            fitsio_sys::ffpgpe(
                fptr,                         /* I - FITS file pointer                      */
                *current_num_rows as i64 + 1, /* I - group to write(1 = 1st group)          */
                1,                            /* I - first vector element to write(1 = 1st) */
                vis.len() as i64,             /* I - number of values to write              */
                vis.as_mut_ptr(),             /* I - array of values that are written       */
                &mut status,                  /* IO - error status                          */
            );
        }
        fits_check_status(status)?;
        *current_num_rows += 1;
        Ok(())
    }

    /// Close this [`UvfitsWriter`] without writing the antenna table, leaving
    /// an incomplete uvfits file. Only use this to abandon a file:
    /// [`UvfitsWriter::write_uvfits_antenna_table`] (which
    /// [`VisWrite::finalise`] calls) already closes the file, and calling this
    /// afterwards returns an error. It would be nice to have this code inside
    /// the `Drop` method, but `Drop` code cannot fail.
    pub fn close(self) -> Result<(), fitsio::errors::Error> {
        trace!("closing fits file ({})", self.path.display());
        let mut status = 0;
        unsafe {
            // ffclos = fits_close_file
            fitsio_sys::ffclos(self.fptr, &mut status);
        }
        fits_check_status(status)
    }
}

impl VisWrite for UvfitsWriter {
    fn write_vis(
        &mut self,
        vis: ArrayView3<Jones<f32>>,
        weights: ArrayView3<f32>,
        vis_ctx: &VisContext,
    ) -> Result<(), IOError> {
        let sel_dims = vis_ctx.sel_dims();
        if vis.dim() != sel_dims {
            return Err(IOError::BadArrayShape(BadArrayShape {
                argument: "vis",
                function: "write_vis_marlu",
                expected: format!("{sel_dims:?}"),
                received: format!("{:?}", vis.dim()),
            }));
        }
        if weights.dim() != sel_dims {
            return Err(IOError::BadArrayShape(BadArrayShape {
                argument: "weights",
                function: "write_vis_marlu",
                expected: format!("{sel_dims:?}"),
                received: format!("{:?}", weights.dim()),
            }));
        }

        let num_avg_timesteps = vis_ctx.num_avg_timesteps();
        let num_avg_chans = vis_ctx.num_avg_chans();
        let num_vis_pols = vis_ctx.num_vis_pols;
        let num_avg_rows = num_avg_timesteps * vis_ctx.sel_baselines.len();

        trace!(
            "self.total_num_rows={}, self.current_num_rows={}, num_avg_rows (selected)={}",
            self.total_num_rows,
            self.current_num_rows,
            num_avg_rows
        );
        assert!(usize::abs_diff(self.total_num_rows, self.current_num_rows) >= num_avg_rows,
            "The incoming number of averaged rows ({num_avg_rows}) plus the current number of rows ({}) exceeds the total number of rows ({})",
            self.current_num_rows,
            self.total_num_rows
        );

        // Ensure our buffer is the correct size. Reusing the buffer means we
        // avoid a heap allocation every time this function is called.
        let num_group_params = GROUP_PARAMS.len() - if self.time_res.is_some() { 0 } else { 1 };
        self.buffer.resize(
            num_group_params + NUM_FLOATS_PER_POL * num_vis_pols * num_avg_chans,
            0.0,
        );
        // Get the group param indices.
        let mut i_u = None;
        let mut i_v = None;
        let mut i_w = None;
        let mut i_baseline = None;
        let mut i_date1 = None;
        let mut i_date2 = None;
        let mut seen_inttim = false;
        for (i, &param) in GROUP_PARAMS.iter().enumerate() {
            if param == "INTTIM" {
                seen_inttim = true;
                if let Some(time_res) = self.time_res {
                    // This only needs to be set once, as it's constant.
                    self.buffer[i] = time_res as f32;
                }
            } else {
                let i = if seen_inttim && self.time_res.is_none() {
                    i - 1
                } else {
                    i
                };
                match param {
                    "UU" => i_u = Some(i),
                    "VV" => i_v = Some(i),
                    "WW" => i_w = Some(i),
                    "BASELINE" => i_baseline = Some(i),
                    "DATE" => {
                        if i_date1.is_none() {
                            i_date1 = Some(i);
                        } else {
                            i_date2 = Some(i);
                        }
                    }
                    other => panic!("Tried to match against unexpected group param '{other}'"),
                }
                // Signal to the compiler that all these indices fit in the
                // buffer.
                assert!(self.buffer.len() >= i);
            }
        }
        let i_u = i_u.expect("is set");
        let i_v = i_v.expect("is set");
        let i_w = i_w.expect("is set");
        let i_baseline = i_baseline.expect("is set");
        let i_date1 = i_date1.expect("is set");
        let i_date2 = i_date2.expect("is set");

        let mut avg_weight: f32;
        let mut avg_flag: bool;
        let mut avg_jones: Jones<f32>;

        let jd_trunc = Epoch::from_jde_utc(self.start_epoch.to_jde_utc_days().floor() + 0.5);

        for (avg_centroid_timestamp, jones_chunk, weight_chunk) in izip!(
            vis_ctx.timeseries(true, true),
            vis.axis_chunks_iter(Axis(0), vis_ctx.avg_time),
            weights.axis_chunks_iter(Axis(0), vis_ctx.avg_time),
        ) {
            let jd_frac = avg_centroid_timestamp - jd_trunc;
            let jd_frac_f32 = jd_frac.to_unit(Unit::Day) as f32;
            let jd_remainder_f32 =
                (jd_frac - Duration::from_days(jd_frac_f32 as f64)).to_unit(Unit::Day) as f32;
            // These only need to be set once per timestep.
            self.buffer[i_date1] = jd_frac_f32;
            self.buffer[i_date2] = jd_remainder_f32;

            let (tile_xyzs, hadec): (Cow<[XyzGeodetic]>, HADec) = if self.precess_uvws {
                let prec_info = precess_time_in_frame(
                    self.uvw_frame,
                    self.array_pos.longitude_rad,
                    self.array_pos.latitude_rad,
                    self.phase_centre,
                    avg_centroid_timestamp,
                    self.dut1,
                );
                (
                    prec_info.precess_xyz(&self.antenna_positions).into(),
                    prec_info.hadec_j2000,
                )
            } else {
                let lmst = get_lmst(
                    self.array_pos.longitude_rad,
                    avg_centroid_timestamp,
                    self.dut1,
                );
                let hadec = self.phase_centre.to_hadec(lmst);
                (self.antenna_positions.as_slice().into(), hadec)
            };
            // uvfits baselines are antenna1 - antenna2 (pyuvdata conjugates
            // every uvfits file on reading on that assumption), so a frame
            // with the other sign is written as the conjugate baseline:
            // `precess_xyz`'s negation is undone and the visibilities
            // conjugated.
            let uvw_sign = if self.precess_uvws {
                self.uvw_frame.baseline_sign()
            } else {
                1.0
            };
            let im_sign = self.uvw_frame.baseline_sign() as f32;

            for ((ant1_idx, ant2_idx), jones_chunk, weight_chunk) in izip!(
                vis_ctx.sel_baselines.iter().copied(),
                jones_chunk.axis_iter(Axis(2)),
                weight_chunk.axis_iter(Axis(2)),
            ) {
                let baseline_xyz = tile_xyzs[ant1_idx] - tile_xyzs[ant2_idx];
                let uvw = UVW::from_xyz(baseline_xyz, hadec) * uvw_sign / VEL_C;

                self.buffer[i_u] = uvw.u as f32;
                self.buffer[i_v] = uvw.v as f32;
                self.buffer[i_w] = uvw.w as f32;
                self.buffer[i_baseline] = if self.use_miriad_baselines {
                    encode_uvfits_baseline_miriad(ant1_idx + 1, ant2_idx + 1)
                } else {
                    encode_uvfits_baseline(ant1_idx + 1, ant2_idx + 1)
                } as f32;

                // MWA/CASA/AOFlagger visibility order is XX,XY,YX,YY
                // UVFits visibility order is XX,YY,XY,YX

                for (jones_chunk, weight_chunk, vis_chunk) in izip!(
                    jones_chunk.axis_chunks_iter(Axis(1), vis_ctx.avg_freq),
                    weight_chunk.axis_chunks_iter(Axis(1), vis_ctx.avg_freq),
                    self.buffer[num_group_params..]
                        .chunks_exact_mut(NUM_FLOATS_PER_POL * num_vis_pols),
                ) {
                    avg_weight = weight_chunk[[0, 0]];
                    avg_jones = jones_chunk[[0, 0]];

                    if !vis_ctx.trivial_averaging() {
                        average_chunk_f64!(
                            jones_chunk,
                            weight_chunk,
                            avg_jones,
                            avg_weight,
                            avg_flag
                        );
                    }

                    // vis_chunk has 12 elements if num_vis_pols is 4, but, it
                    // is possible that this is 2 instead. By iterating over the
                    // Jones elements and applying them, we write the correct
                    // polarisations for however long vis_chunk actually is.
                    vis_chunk
                        .iter_mut()
                        .zip([
                            avg_jones[0].re,
                            im_sign * avg_jones[0].im,
                            avg_weight,
                            avg_jones[3].re,
                            im_sign * avg_jones[3].im,
                            avg_weight,
                            avg_jones[1].re,
                            im_sign * avg_jones[1].im,
                            avg_weight,
                            avg_jones[2].re,
                            im_sign * avg_jones[2].im,
                            avg_weight,
                        ])
                        .for_each(|(vis_chunk_element, vis)| {
                            *vis_chunk_element = vis;
                        });
                }

                Self::write_vis_row_inner(self.fptr, &mut self.current_num_rows, &mut self.buffer)?;
            }
        }

        Ok(())
    }

    fn finalise(&mut self) -> Result<(), IOError> {
        self.write_uvfits_antenna_table()?;
        Ok(())
    }
}

fn fits_write_int(
    fptr: *mut fitsio_sys::fitsfile,
    keyname: &str,
    value: i64,
    comment: Option<&str>,
) -> Result<(), FitsioOrCStringError> {
    let mut status = 0;
    let keyname = CString::new(keyname)?;
    let comment = match comment {
        Some(c) => Some(CString::new(c)?),
        None => None,
    };
    unsafe {
        // ffukyj = fits_update_key_lng
        fitsio_sys::ffukyj(
            fptr,                                                      /* I - FITS file pointer  */
            keyname.as_ptr(),                                          /* I - keyword name       */
            value,                                                     /* I - keyword value      */
            comment.as_ref().map_or(std::ptr::null(), |c| c.as_ptr()), /* I - keyword comment    */
            &mut status,                                               /* IO - error status      */
        );
    }
    fits_check_status(status)?;
    Ok(())
}

fn fits_write_double(
    fptr: *mut fitsio_sys::fitsfile,
    keyname: &str,
    value: f64,
    comment: Option<&str>,
) -> Result<(), FitsioOrCStringError> {
    let mut status = 0;
    let keyname = CString::new(keyname)?;
    let comment = match comment {
        Some(c) => Some(CString::new(c)?),
        None => None,
    };
    unsafe {
        // ffukyd = fits_update_key_dbl
        fitsio_sys::ffukyd(
            fptr,                                                      /* I - FITS file pointer  */
            keyname.as_ptr(),                                          /* I - keyword name       */
            value,                                                     /* I - keyword value      */
            -15,                                                       /* I - no of decimals     */
            comment.as_ref().map_or(std::ptr::null(), |c| c.as_ptr()), /* I - keyword comment    */
            &mut status,                                               /* IO - error status      */
        );
    }

    fits_check_status(status)?;
    Ok(())
}

fn fits_write_string(
    fptr: *mut fitsio_sys::fitsfile,
    keyname: &str,
    value: &str,
    comment: Option<&str>,
) -> Result<(), FitsioOrCStringError> {
    let mut status = 0;
    let keyname = CString::new(keyname)?;
    let value = CString::new(value)?;
    let comment = match comment {
        Some(c) => Some(CString::new(c)?),
        None => None,
    };
    unsafe {
        // ffukys = fits_update_key_str
        fitsio_sys::ffukys(
            fptr,                                                      /* I - FITS file pointer  */
            keyname.as_ptr(),                                          /* I - keyword name       */
            value.as_ptr(),                                            /* I - keyword value      */
            comment.as_ref().map_or(std::ptr::null(), |c| c.as_ptr()), /* I - keyword comment    */
            &mut status,
        ); /* IO - error status      */
    }
    fits_check_status(status)?;
    Ok(())
}

/// Write a string keyword that may be longer than the 68 characters one
/// header card holds, using the `CONTINUE` long string convention (as the
/// metafits does for `CHANNELS`).
fn fits_write_long_string(
    fptr: *mut fitsio_sys::fitsfile,
    keyname: &str,
    value: &str,
    comment: &str,
) -> Result<(), FitsioOrCStringError> {
    let mut status = 0;
    let keyname = CString::new(keyname)?;
    let value = CString::new(value)?;
    let comment = CString::new(comment)?;
    let comment_ptr = comment.as_ptr();
    unsafe {
        // ffplsw = fits_write_key_longwarn: says that the file may use the
        // long string convention. It does nothing if that is already said.
        fitsio_sys::ffplsw(fptr, &mut status);
        // ffukls = fits_update_key_longstr
        fitsio_sys::ffukls(
            fptr,
            keyname.as_ptr(),
            value.as_ptr(),
            comment_ptr,
            &mut status,
        );
    }
    fits_check_status(status)?;
    Ok(())
}

/// Check that a caller gave one flag per antenna or channel.
fn check_flag_count(
    argument: &'static str,
    function: &'static str,
    expected: usize,
    flags: &[bool],
) -> Result<(), BadArrayShape> {
    if flags.len() != expected {
        return Err(BadArrayShape {
            argument,
            function,
            expected: format!("{expected}"),
            received: format!("{}", flags.len()),
        });
    }
    Ok(())
}

/// Delete a keyword from the current HDU, if it is there.
fn fits_delete_key(
    fptr: *mut fitsio_sys::fitsfile,
    keyname: &str,
) -> Result<(), FitsioOrCStringError> {
    // cfitsio's KEY_NO_EXIST
    const KEY_NO_EXIST: i32 = 202;
    let mut status = 0;
    let keyname = CString::new(keyname)?;
    unsafe {
        // ffdkey = fits_delete_key
        fitsio_sys::ffdkey(fptr, keyname.as_ptr(), &mut status);
        if status == KEY_NO_EXIST {
            // The failed lookup is also on cfitsio's error message stack.
            fitsio_sys::ffcmsg();
            return Ok(());
        }
    }
    fits_check_status(status)?;
    Ok(())
}

fn fits_write_comment(
    fptr: *mut fitsio_sys::fitsfile,
    comment: &str,
) -> Result<(), FitsioOrCStringError> {
    let mut status = 0;
    let comment = CString::new(comment)?;
    unsafe {
        // ffpcom = fits_write_comment
        fitsio_sys::ffpcom(
            fptr,
            comment.as_ptr(), /* I - comment string      */
            &mut status,      /* IO - error status       */
        );
    }
    fits_check_status(status)?;
    Ok(())
}

fn fits_write_history(
    fptr: *mut fitsio_sys::fitsfile,
    history: &str,
) -> Result<(), FitsioOrCStringError> {
    let mut status = 0;
    let history = CString::new(history)?;
    unsafe {
        // ffphis = fits_write_history
        fitsio_sys::ffphis(
            fptr,
            history.as_ptr(), /* I - history string     */
            &mut status,      /* IO - error status      */
        );
    }
    fits_check_status(status)?;
    Ok(())
}

#[derive(thiserror::Error, Debug)]
pub(super) enum FitsioOrCStringError {
    #[error(transparent)]
    Fitsio(#[from] fitsio::errors::Error),

    #[error(transparent)]
    Nul(#[from] std::ffi::NulError),
}

#[cfg(all(test, feature = "mwalib"))]
mod tests {
    use std::io::Read;

    use approx::{abs_diff_eq, assert_abs_diff_eq};
    use fitsio::{
        hdu::{FitsHdu, HduInfo},
        FitsFile,
    };
    use mwalib::{
        _get_fits_col, _get_optional_fits_key_long_string, _get_required_fits_key,
        _get_required_fits_key_long_string, fits_open, fits_open_hdu, get_fits_col,
        get_optional_fits_key, get_optional_fits_key_long_string, get_required_fits_key,
        get_required_fits_key_long_string, CorrelatorContext,
    };
    use ndarray::Array3;
    use tempfile::NamedTempFile;

    use super::*;
    use crate::{
        constants::{
            COTTER_MWA_HEIGHT_METRES, COTTER_MWA_LATITUDE_RADIANS, COTTER_MWA_LONGITUDE_RADIANS,
        },
        selection::VisSelection,
        ENH,
    };

    macro_rules! assert_short_string_keys_eq {
        ($keys:expr, $left_fptr:expr, $left_hdu:expr, $right_fptr:expr, $right_hdu:expr) => {
            for key in $keys {
                match (
                    get_required_fits_key!($left_fptr, &$left_hdu, key),
                    get_required_fits_key!($right_fptr, &$right_hdu, key),
                ) {
                    (Ok::<String, _>(left_val), Ok::<String, _>(right_val)) => {
                        assert_eq!(left_val, right_val, "mismatch for short string key {}", key,);
                    }
                    (Err(err), Ok(right_val)) => {
                        panic!(
                            "unable to get left short string key {}. Right val={:?}. err={}",
                            key, right_val, err
                        );
                    }
                    (.., Err(err)) => {
                        panic!("unable to get right short string key {}. {}", key, err);
                    }
                }
            }
        };
    }

    macro_rules! assert_f32_string_keys_eq {
        ($keys:expr, $left_fptr:expr, $left_hdu:expr, $right_fptr:expr, $right_hdu:expr) => {
            for key in $keys {
                match (
                    get_required_fits_key!($left_fptr, &$left_hdu, key),
                    get_required_fits_key!($right_fptr, &$right_hdu, key),
                ) {
                    (Ok::<f32, _>(left_val), Ok(right_val)) => {
                        assert!(
                            abs_diff_eq!(left_val, right_val, epsilon = 1e-7),
                            "mismatch for short f32 key {}. {} != {}",
                            key,
                            left_val,
                            right_val
                        );
                    }
                    (Err(err), Ok(right_val)) => {
                        panic!(
                            "unable to get left short f32 key {}. Right val={}. err={}",
                            key, right_val, err
                        );
                    }
                    (.., Err(err)) => {
                        panic!("unable to get right short f32 key {}. {}", key, err);
                    }
                }
            }
        };
    }

    macro_rules! assert_table_column_descriptions_match {
        ( $left_fptr:expr, $left_hdu:expr, $right_fptr:expr, $right_hdu:expr ) => {
            match (&$left_hdu.info, &$right_hdu.info) {
                (
                    HduInfo::TableInfo {
                        column_descriptions: left_columns,
                        ..
                    },
                    HduInfo::TableInfo {
                        column_descriptions: right_columns,
                        ..
                    },
                ) => {
                    for (col_idx, (left_col, right_col)) in
                        izip!(left_columns, right_columns).enumerate()
                    {
                        assert_eq!(
                            left_col, right_col,
                            "column description at index {} does not match",
                            col_idx
                        );
                    }
                    left_columns
                        .iter()
                        .map(|col| col.name.clone())
                        .collect::<Vec<String>>()
                }
                _ => {
                    panic!("could not read left ant HDU as a table")
                }
            }
        };
    }

    macro_rules! assert_table_string_column_values_match {
        ( $col_names:expr, $left_fptr:expr, $left_hdu:expr, $right_fptr:expr, $right_hdu:expr ) => {
            for col_name in $col_names {
                let left_col: Vec<String> =
                    get_fits_col!($left_fptr, &$left_hdu, col_name).unwrap();
                let right_col: Vec<String> =
                    get_fits_col!($right_fptr, &$right_hdu, col_name).unwrap();
                assert_eq!(
                    left_col.len(),
                    right_col.len(),
                    "tables not the same length."
                );
                for (row_idx, (left_cell, right_cell)) in izip!(left_col, right_col).enumerate() {
                    assert_eq!(
                        left_cell, right_cell,
                        "cells don't match in column {}, row {}",
                        col_name, row_idx
                    );
                }
            }
        };
    }

    macro_rules! assert_table_f64_column_values_match {
        ( $col_names:expr, $left_fptr:expr, $left_hdu:expr, $right_fptr:expr, $right_hdu:expr ) => {
            for col_name in $col_names {
                let left_col: Vec<f64> = get_fits_col!($left_fptr, &$left_hdu, col_name).unwrap();
                let right_col: Vec<f64> =
                    get_fits_col!($right_fptr, &$right_hdu, col_name).unwrap();
                assert_eq!(
                    left_col.len(),
                    right_col.len(),
                    "tables not the same length."
                );
                for (row_idx, (left_cell, right_cell)) in izip!(left_col, right_col).enumerate() {
                    assert!(
                        abs_diff_eq!(left_cell, right_cell, epsilon = 1e-7),
                        "cells don't match in column {}, row {}. {} != {}",
                        col_name,
                        row_idx,
                        left_cell,
                        right_cell
                    );
                }
            }
        };
    }

    macro_rules! assert_table_vector_f64_column_values_match {
        ( $col_descriptions:expr, $col_info:expr, $row_len:expr, $left_fptr:expr, $left_hdu:expr, $right_fptr:expr, $right_hdu:expr ) => {
            for (col_name, len) in $col_info
                .into_iter()
                .map(|(_str, len)| (_str.to_string(), len))
            {
                let col_num = $col_descriptions
                    .iter()
                    .position(|description| description == &col_name)
                    .expect(format!("could not find a column with the name {}", col_name).as_str());

                let mut status = 0;
                let mut left_cell_vector: Vec<f64> = vec![0.0; len as usize];
                let mut right_cell_vector: Vec<f64> = vec![0.0; len as usize];

                for row_idx in 0..$row_len {
                    unsafe {
                        fitsio_sys::ffgcvd(
                            $left_fptr.as_raw(),
                            (col_num + 1) as _,
                            (row_idx + 1) as _,
                            1,
                            len,
                            0 as _,
                            left_cell_vector.as_mut_ptr() as _,
                            &mut 0,
                            &mut status,
                        );
                        fits_check_status(status).unwrap();
                        fitsio_sys::ffgcvd(
                            $right_fptr.as_raw(),
                            (col_num + 1) as _,
                            (row_idx + 1) as _,
                            1,
                            len,
                            0 as _,
                            right_cell_vector.as_mut_ptr() as _,
                            &mut 0,
                            &mut status,
                        );
                        fits_check_status(status).unwrap();
                    }
                    for (cell_idx, (&left_cell, &right_cell)) in
                        izip!(&left_cell_vector, &right_cell_vector).enumerate()
                    {
                        assert!(
                            abs_diff_eq!(left_cell, right_cell, epsilon = 1e-7),
                            "cells don't match in column {}, row {}, cell index {}. {} != {}",
                            col_name,
                            row_idx,
                            cell_idx,
                            left_cell,
                            right_cell
                        );
                    }
                }
            }
        };
    }

    #[allow(dead_code)]
    pub(crate) fn assert_uvfits_primary_header_eq(
        left_fptr: &mut FitsFile,
        right_fptr: &mut FitsFile,
    ) {
        let left_primary_hdu = fits_open_hdu!(left_fptr, 0).unwrap();
        let right_primary_hdu = fits_open_hdu!(right_fptr, 0).unwrap();

        assert_short_string_keys_eq!(
            vec![
                "SIMPLE", "EXTEND", "GROUPS", "GCOUNT", "PTYPE1", "PTYPE2", "PTYPE3", "PTYPE4",
                "PTYPE5", "CTYPE2", "CTYPE3", "CTYPE4", "CTYPE5", "CTYPE6", "TELESCOP", "INSTRUME",
                "DATE-OBS",
                // WONTFIX:
                // "PCOUNT" // We use 2 DATEs, cotter uses 1
                // "METAVER",
                // "COTVER"
                // "MWAPYVER",
                // "OBJECT",
            ],
            left_fptr,
            left_primary_hdu,
            right_fptr,
            right_primary_hdu
        );

        assert_f32_string_keys_eq!(
            vec![
                "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "NAXIS3", "NAXIS4", "NAXIS5", "NAXIS6",
                "BSCALE", "PSCAL1", "PZERO1", "PSCAL2", "PZERO2", "PSCAL3", "PZERO3", "PSCAL4",
                "PZERO4", "PSCAL5", "PZERO5", "CRVAL2", "CRPIX2", "CDELT2", "CRVAL3", "CDELT3",
                "CRPIX3",
                // This is actually incorrect in Cotter, see https://github.com/MWATelescope/Birli/issues/6
                // "CRVAL4",
                "CDELT4", "CRPIX4", "CRVAL5", "CRPIX5", "CDELT5", "CRVAL6", "CRPIX6", "CDELT6",
                "EPOCH", "OBSRA",
                "OBSDEC",
                // "FIBRFACT"
                // the velocity factor of electric fields in RG-6 like coax.
                // this is incorrect in Cotter. It writes 2.0 instead of 1.204
            ],
            left_fptr,
            left_primary_hdu,
            right_fptr,
            right_primary_hdu
        );
    }

    #[allow(dead_code)]
    pub(crate) fn assert_uvfits_ant_header_eq(left_fptr: &mut FitsFile, right_fptr: &mut FitsFile) {
        let left_ant_hdu = fits_open_hdu!(left_fptr, 1).unwrap();
        let right_ant_hdu = fits_open_hdu!(right_fptr, 1).unwrap();

        assert_short_string_keys_eq!(
            vec![
                "XTENSION", "TTYPE1", "TFORM1", "TTYPE2", "TFORM2", "TUNIT2", "TTYPE3", "TFORM3",
                "TTYPE4", "TFORM4", "TTYPE5", "TFORM5", "TUNIT5", "TTYPE6", "TFORM6", "TTYPE7",
                "TFORM7", "TUNIT7", "TTYPE8", "TFORM8", "TTYPE9", "TFORM9", "TTYPE10", "TFORM10",
                "TUNIT10", "TTYPE11", "TFORM11", "EXTNAME", "TIMSYS", "ARRNAM", "RDATE"
            ],
            left_fptr,
            left_ant_hdu,
            right_fptr,
            right_ant_hdu
        );

        assert_f32_string_keys_eq!(
            vec![
                "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "GCOUNT", "TFIELDS", //
                "ARRAYX", "ARRAYY", "ARRAYZ",
                // "FREQ", // This is incorrect in Cotter. See: https://github.com/MWATelescope/Birli/issues/6
                // "GSTIA0", // TODO: this is off from Cotter by about 5e-2
                // "PCOUNT" // We use 2 DATEs, cotter uses 1
                "DEGPDY", "POLARX", "POLARY", "UT1UTC", "DATUTC", "NUMORB", "NOPCAL",
                "FREQID",
                // "IATUTC", // Cotter hard-codes 33, which is wrong after 2008-12-31.
            ],
            left_fptr,
            left_ant_hdu,
            right_fptr,
            right_ant_hdu
        );
    }

    #[allow(dead_code)]
    pub(crate) fn get_group_column_description(
        fptr: &mut FitsFile,
        hdu: &FitsHdu,
    ) -> Result<Vec<String>, mwalib::FitsError> {
        let pcount: usize = get_required_fits_key!(fptr, hdu, "PCOUNT")?;
        let mut result = Vec::with_capacity(pcount);
        for p in 0..pcount {
            let ptype: String =
                get_required_fits_key!(fptr, hdu, format!("PTYPE{}", p + 1).as_str())?;
            result.push(ptype);
        }
        Ok(result)
    }

    #[allow(dead_code)]
    macro_rules! assert_group_column_descriptions_match {
        ( $left_fptr:expr, $left_hdu:expr, $right_fptr:expr, $right_hdu:expr ) => {
            match (
                get_group_column_description($left_fptr, $left_hdu),
                get_group_column_description($left_fptr, $left_hdu),
            ) {
                (Ok(left_columns), Ok(right_columns)) => {
                    for (col_idx, (left_col, right_col)) in
                        izip!(&left_columns, &right_columns).enumerate()
                    {
                        assert_eq!(
                            left_col, right_col,
                            "column description at index {} does not match",
                            col_idx
                        );
                    }
                    left_columns
                }
                _ => {
                    panic!("could not read HDUs as group table")
                }
            }
        };
    }

    #[allow(dead_code)]
    pub(crate) fn assert_uvfits_vis_table_eq(left_fptr: &mut FitsFile, right_fptr: &mut FitsFile) {
        let left_vis_hdu = fits_open_hdu!(left_fptr, 0).unwrap();
        let right_vis_hdu = fits_open_hdu!(right_fptr, 0).unwrap();

        let column_info = assert_group_column_descriptions_match!(
            left_fptr,
            &left_vis_hdu,
            right_fptr,
            &right_vis_hdu
        );

        let left_length: usize =
            get_required_fits_key!(left_fptr, &left_vis_hdu, "GCOUNT").unwrap();
        let right_length: usize =
            get_required_fits_key!(right_fptr, &right_vis_hdu, "GCOUNT").unwrap();

        assert_eq!(left_length, right_length, "group lengths don't match");
        let group_len = left_length;

        let pcount = get_required_fits_key!(left_fptr, &left_vis_hdu, "PCOUNT").unwrap();
        let floats_per_pol: usize =
            get_required_fits_key!(left_fptr, &left_vis_hdu, "NAXIS2").unwrap();
        let num_pols: usize = get_required_fits_key!(left_fptr, &left_vis_hdu, "NAXIS3").unwrap();
        let num_fine_freq_chans: usize =
            get_required_fits_key!(left_fptr, &left_vis_hdu, "NAXIS4").unwrap();

        let mut left_group_params: Vec<f32> = vec![0.0; pcount];
        let mut right_group_params: Vec<f32> = vec![0.0; pcount];
        let mut left_vis: Vec<f32> = vec![0.0; num_fine_freq_chans * num_pols * floats_per_pol];
        let mut right_vis: Vec<f32> = vec![0.0; num_fine_freq_chans * num_pols * floats_per_pol];
        let mut status = 0;

        let baseline_col_num = column_info
            .iter()
            .position(|name| name == &String::from("BASELINE"))
            .unwrap();

        for row_idx in 0..group_len {
            unsafe {
                // ffggpe = fits_read_grppar_flt
                fitsio_sys::ffggpe(
                    left_fptr.as_raw(),             /* I - FITS file pointer                       */
                    1 + row_idx as i64, /* I - group to read (1 = 1st group)           */
                    1,                  /* I - first vector element to read (1 = 1st)  */
                    pcount as i64,      /* I - number of values to read                */
                    left_group_params.as_mut_ptr(), /* O - array of values that are returned       */
                    &mut status, /* IO - error status                           */
                );
                fits_check_status(status).unwrap();
                // ffggpe = fits_read_grppar_flt
                fitsio_sys::ffggpe(
                    right_fptr.as_raw(),             /* I - FITS file pointer                       */
                    1 + row_idx as i64, /* I - group to read (1 = 1st group)           */
                    1,                  /* I - first vector element to read (1 = 1st)  */
                    pcount as i64,      /* I - number of values to read                */
                    right_group_params.as_mut_ptr(), /* O - array of values that are returned       */
                    &mut status, /* IO - error status                           */
                );
                fits_check_status(status).unwrap();
            }

            for (param_name, left_group_param, right_group_param) in
                izip!(&column_info, &left_group_params, &right_group_params)
            {
                assert!(
                    abs_diff_eq!(*left_group_param, *right_group_param, epsilon = 1e-7),
                    "cells don't match in param {param_name}, row {row_idx}. {left_group_param} != {right_group_param}"
                );
            }

            // Don't compare autocorrelations because they're broken.
            let (ant1, ant2) = decode_uvfits_baseline(left_group_params[baseline_col_num] as usize);
            if ant1 == ant2 {
                continue;
            }

            unsafe {
                // ffgpve = fits_read_sel_flt
                fitsio_sys::ffgpve(
                    left_fptr.as_raw(),    /* I - FITS file pointer                       */
                    1 + row_idx as i64,    /* I - group to read (1 = 1st group)           */
                    1,                     /* I - first vector element to read (1 = 1st)  */
                    left_vis.len() as i64, /* I - number of values to read                */
                    0.0,                   /* I - value for undefined pixels              */
                    left_vis.as_mut_ptr(), /* O - array of values that are returned       */
                    &mut 0,                /* O - set to 1 if any values are null; else 0 */
                    &mut status,           /* IO - error status                           */
                );
                fits_check_status(status).unwrap();

                // ffgpve = fits_read_sel_flt
                fitsio_sys::ffgpve(
                    right_fptr.as_raw(),    /* I - FITS file pointer                       */
                    1 + row_idx as i64,     /* I - group to read (1 = 1st group)           */
                    1,                      /* I - first vector element to read (1 = 1st)  */
                    right_vis.len() as i64, /* I - number of values to read                */
                    0.0,                    /* I - value for undefined pixels              */
                    right_vis.as_mut_ptr(), /* O - array of values that are returned       */
                    &mut 0,                 /* O - set to 1 if any values are null; else 0 */
                    &mut status,            /* IO - error status                           */
                );
                fits_check_status(status).unwrap();
            }

            for (vis_idx, (left_val, right_val)) in izip!(&left_vis, &right_vis).enumerate() {
                assert!(
                    abs_diff_eq!(*left_val, *right_val, epsilon = 1e-7),
                    "cells don't match in row {}, vis index {}. {:?} != {:?}",
                    row_idx,
                    vis_idx,
                    left_vis,
                    right_vis
                );
            }
        }
    }

    #[allow(dead_code)]
    pub(crate) fn assert_uvfits_ant_table_eq(left_fptr: &mut FitsFile, right_fptr: &mut FitsFile) {
        let left_ant_hdu = fits_open_hdu!(left_fptr, 1).unwrap();
        let right_ant_hdu = fits_open_hdu!(right_fptr, 1).unwrap();

        let column_info = assert_table_column_descriptions_match!(
            left_fptr,
            left_ant_hdu,
            right_fptr,
            right_ant_hdu
        );

        let first_col_name = &column_info[0];
        let left_length = {
            let left_annames: Vec<String> =
                get_fits_col!(left_fptr, &left_ant_hdu, first_col_name.as_str()).unwrap();
            left_annames.len()
        };
        let right_length = {
            let right_annames: Vec<String> =
                get_fits_col!(right_fptr, &right_ant_hdu, first_col_name.as_str()).unwrap();
            right_annames.len()
        };
        assert_eq!(left_length, right_length, "column lengths don't match");
        let row_len = left_length;

        assert_table_string_column_values_match!(
            &["ANNAME", "POLTYA", "POLTYB"],
            left_fptr,
            &left_ant_hdu,
            right_fptr,
            &right_ant_hdu
        );

        assert_table_f64_column_values_match!(
            &["NOSTA", "MNTSTA", "STAXOF", "POLAA", "POLAB"],
            left_fptr,
            &left_ant_hdu,
            right_fptr,
            &right_ant_hdu
        );

        assert_table_vector_f64_column_values_match!(
            column_info,
            vec![("STABXYZ", 3), ("POLCALA", 3), ("POLCALB", 3)],
            row_len,
            left_fptr,
            &left_ant_hdu,
            right_fptr,
            &right_ant_hdu
        );
    }

    pub fn get_mwa_legacy_context() -> CorrelatorContext {
        CorrelatorContext::new(
            "tests/data/1196175296_mwa_ord/1196175296.metafits",
            &[
                "tests/data/1196175296_mwa_ord/1196175296_20171201145440_gpubox01_00.fits",
                "tests/data/1196175296_mwa_ord/1196175296_20171201145440_gpubox02_00.fits",
                "tests/data/1196175296_mwa_ord/1196175296_20171201145540_gpubox01_01.fits",
                "tests/data/1196175296_mwa_ord/1196175296_20171201145540_gpubox02_01.fits",
            ],
        )
        .unwrap()
    }

    #[test]
    pub(crate) fn uvfits_from_mwalib_matches_cotter_header() {
        let corr_ctx = get_mwa_legacy_context();

        let tmp_uvfits_file = NamedTempFile::new().unwrap();

        let vis_sel = VisSelection::from_mwalib(&corr_ctx).unwrap();

        let array_pos = LatLngHeight {
            longitude_rad: COTTER_MWA_LONGITUDE_RADIANS,
            latitude_rad: COTTER_MWA_LATITUDE_RADIANS,
            height_metres: COTTER_MWA_HEIGHT_METRES,
        };

        let phase_centre = RADec::from_mwalib_phase_or_pointing(&corr_ctx.metafits_context);

        let obs_name = &corr_ctx.metafits_context.obs_name;

        let vis_ctx = VisContext::from_mwalib(
            &corr_ctx,
            &vis_sel.timestep_range,
            &vis_sel.coarse_chan_range,
            &vis_sel.baseline_idxs,
            1,
            1,
        );

        let (names, positions): (Vec<String>, Vec<XyzGeodetic>) = corr_ctx
            .metafits_context
            .antennas
            .iter()
            .map(|antenna| {
                let position_enh = ENH {
                    e: antenna.east_m,
                    n: antenna.north_m,
                    h: antenna.height_m,
                };
                let position = position_enh.to_xyz(array_pos.latitude_rad);
                (antenna.tile_name.clone(), position)
            })
            .unzip();

        let mut u = UvfitsWriter::from_marlu(
            tmp_uvfits_file.path(),
            &vis_ctx,
            array_pos,
            phase_centre,
            Duration::default(),
            Some(obs_name),
            names,
            positions,
            true,
            None,
        )
        .unwrap();
        for _timestep_index in vis_sel.timestep_range.clone() {
            for (baseline_index, (tile1, tile2)) in vis_sel
                .get_ant_pairs(&corr_ctx.metafits_context)
                .into_iter()
                .enumerate()
            {
                u.write_vis_row(
                    UVW::default(),
                    tile1,
                    tile2,
                    Epoch::from_gpst_seconds(1196175296.0),
                    (baseline_index..baseline_index + corr_ctx.num_coarse_chans)
                        .map(|int| int as f32)
                        .collect::<Vec<_>>()
                        .as_slice(),
                )
                .unwrap();
            }
        }
        u.finalise().unwrap();

        let cotter_uvfits_path = Path::new("tests/data/1196175296_mwa_ord/1196175296.uvfits");

        let mut birli_fptr = fits_open!(&tmp_uvfits_file.path()).unwrap();
        let mut cotter_fptr = fits_open!(&cotter_uvfits_path).unwrap();

        assert_uvfits_primary_header_eq(&mut birli_fptr, &mut cotter_fptr);
    }

    #[test]
    pub(crate) fn uvfits_from_marlu_matches_cotter_header() {
        let corr_ctx = get_mwa_legacy_context();

        let tmp_uvfits_file = NamedTempFile::new().unwrap();

        let vis_sel = VisSelection::from_mwalib(&corr_ctx).unwrap();

        let vis_ctx = VisContext::from_mwalib(
            &corr_ctx,
            &vis_sel.timestep_range,
            &vis_sel.coarse_chan_range,
            &vis_sel.baseline_idxs,
            1,
            1,
        );

        let array_pos = LatLngHeight {
            longitude_rad: COTTER_MWA_LONGITUDE_RADIANS,
            latitude_rad: COTTER_MWA_LATITUDE_RADIANS,
            height_metres: COTTER_MWA_HEIGHT_METRES,
        };

        let (names, positions): (Vec<String>, Vec<XyzGeodetic>) = corr_ctx
            .metafits_context
            .antennas
            .iter()
            .map(|antenna| {
                let position_enh = ENH {
                    e: antenna.east_m,
                    n: antenna.north_m,
                    h: antenna.height_m,
                };
                let position = position_enh.to_xyz(array_pos.latitude_rad);
                (antenna.tile_name.clone(), position)
            })
            .unzip();

        let mut u = UvfitsWriter::from_marlu(
            tmp_uvfits_file.path(),
            &vis_ctx,
            array_pos,
            RADec::from_mwalib_phase_or_pointing(&corr_ctx.metafits_context),
            Duration::default(),
            Some(&corr_ctx.metafits_context.obs_name),
            names,
            positions,
            true,
            None,
        )
        .unwrap();
        for _timestep_index in 0..vis_ctx.num_sel_timesteps {
            for (baseline_index, (tile1, tile2)) in vis_ctx.sel_baselines.iter().enumerate() {
                u.write_vis_row(
                    UVW::default(),
                    *tile1,
                    *tile2,
                    vis_ctx.start_timestamp,
                    (baseline_index..baseline_index + vis_ctx.num_sel_chans)
                        .map(|int| int as f32)
                        .collect::<Vec<_>>()
                        .as_slice(),
                )
                .unwrap();
            }
        }
        u.finalise().unwrap();

        let cotter_uvfits_path = Path::new("tests/data/1196175296_mwa_ord/1196175296.uvfits");

        let mut birli_fptr = fits_open!(&tmp_uvfits_file.path()).unwrap();
        let mut cotter_fptr = fits_open!(&cotter_uvfits_path).unwrap();

        assert_uvfits_primary_header_eq(&mut birli_fptr, &mut cotter_fptr);
    }

    #[test]
    fn test_iat_minus_utc_s() {
        // TAI - UTC from the IERS leap second table.
        for ((y, mo, d, h, mi, sec), expected) in [
            ((1999, 1, 1, 0, 0, 0), 32.0),
            ((2008, 12, 31, 23, 59, 59), 33.0),
            ((2009, 1, 1, 0, 0, 0), 34.0),
            ((2015, 6, 30, 12, 0, 0), 35.0),
            ((2015, 7, 1, 0, 0, 0), 36.0),
            ((2016, 12, 31, 12, 0, 0), 36.0),
            ((2016, 12, 31, 23, 59, 59), 36.0),
            ((2017, 1, 1, 0, 0, 0), 37.0),
            ((2017, 12, 1, 14, 54, 38), 37.0),
            ((2026, 9, 5, 12, 0, 0), 37.0),
        ] {
            let epoch = Epoch::from_gregorian_utc(y, mo, d, h, mi, sec, 0);
            assert_abs_diff_eq!(iat_minus_utc_s(epoch), expected);
        }
        // UTC is undefined before 1960.
        let epoch = Epoch::from_gregorian_utc(1959, 1, 1, 0, 0, 0, 0);
        assert_abs_diff_eq!(iat_minus_utc_s(epoch), 0.0);
    }

    #[test]
    fn test_creation_date_strings() {
        // 2026-11-23T22:06:10 UTC
        let epoch = Epoch::from_unix_seconds(1_795_471_570.0);
        assert_eq!(
            get_creation_date_strings(epoch),
            ("2026-11-23T22:06:10".to_string(), "2026-11-23".to_string())
        );
    }

    /// `SOURCE_DATE_EPOCH` replaces the current time when it is a number.
    #[test]
    fn test_creation_unix_seconds() {
        assert_abs_diff_eq!(creation_unix_seconds(None, 5.), 5.);
        assert_abs_diff_eq!(
            creation_unix_seconds(Some(" 1795471570\n"), 5.),
            1_795_471_570.
        );
        assert_abs_diff_eq!(creation_unix_seconds(Some("yesterday"), 5.), 5.);
        assert_abs_diff_eq!(creation_unix_seconds(Some(""), 5.), 5.);
    }

    /// The primary header says when the file was written.
    #[test]
    fn test_new_uvfits_has_creation_date() {
        let tmp_uvfits_file = NamedTempFile::new().unwrap();
        let before = creation_epoch();
        let start_epoch = Epoch::from_gpst_seconds(1065880128.0);
        let mut u = UvfitsWriter::new(
            tmp_uvfits_file.path(),
            1,
            1,
            2,
            start_epoch,
            None,
            40e3,
            170e6,
            3,
            RADec::from_degrees(0.0, 60.0),
            Some("test"),
            LatLngHeight::mwa(),
            vec!["Tile1".into(), "Tile2".into()],
            vec![XyzGeodetic::default(); 2],
            Duration::default(),
            true,
            None,
        )
        .unwrap();
        u.write_vis_row(UVW::default(), 0, 1, start_epoch, &[0.0, 1.0])
            .unwrap();
        u.finalise().unwrap();
        let after = creation_epoch();

        let mut fptr = fits_open!(tmp_uvfits_file.path()).unwrap();
        let hdu = fits_open_hdu!(&mut fptr, 0).unwrap();
        let date: String = get_required_fits_key!(&mut fptr, &hdu, "DATE").unwrap();
        let date_map: String = get_required_fits_key!(&mut fptr, &hdu, "DATE-MAP").unwrap();
        // the file was written between `before` and `after`, which could be
        // either side of a second or a midnight.
        let (before_date, before_date_map) = get_creation_date_strings(before);
        let (after_date, after_date_map) = get_creation_date_strings(after);
        assert!(before_date <= date && date <= after_date, "{date}");
        assert!(
            date_map == before_date_map || date_map == after_date_map,
            "{date_map}"
        );
        assert_eq!(date.len(), "2026-11-23T22:06:10".len());
        // the observation date is something else entirely.
        let date_obs: String = get_required_fits_key!(&mut fptr, &hdu, "DATE-OBS").unwrap();
        assert!(date_obs.starts_with("2013-10-15"), "{date_obs}");
    }

    #[test]
    // Make a tiny uvfits file. The result has been verified by CASA's
    // "importuvfits" function.
    fn test_new_uvfits_is_sensible() {
        let tmp_uvfits_file = NamedTempFile::new().unwrap();
        let num_timesteps = 1;
        let num_baselines = 3;
        let num_chans = 2;
        let obsid = 1065880128;
        let start_epoch = Epoch::from_gpst_seconds(obsid as f64);

        let names = vec!["Tile1".into(), "Tile2".into(), "Tile3".into()];
        let positions: Vec<XyzGeodetic> = (0..names.len())
            .map(|i| XyzGeodetic {
                x: i as f64,
                y: i as f64 * 2.0,
                z: i as f64 * 3.0,
            })
            .collect();

        let mut u = UvfitsWriter::new(
            tmp_uvfits_file.path(),
            num_timesteps,
            num_baselines,
            num_chans,
            start_epoch,
            None,
            40e3,
            170e6,
            3,
            RADec::from_degrees(0.0, 60.0),
            Some("test"),
            LatLngHeight::mwa(),
            names,
            positions,
            Duration::default(),
            true,
            None,
        )
        .unwrap();

        for _timestep_index in 0..num_timesteps {
            for baseline_index in 0..num_baselines {
                let (tile1, tile2) = match baseline_index {
                    0 => (0, 1),
                    1 => (0, 2),
                    2 => (1, 2),
                    _ => unreachable!(),
                };

                u.write_vis_row(
                    UVW::default(),
                    tile1,
                    tile2,
                    start_epoch,
                    (baseline_index..baseline_index + num_chans)
                        .map(|int| int as f32)
                        .collect::<Vec<_>>()
                        .as_slice(),
                )
                .unwrap();
            }
        }

        u.finalise().unwrap();
    }

    /// This test ensures center frequencies are calculated correctly.
    /// See: <https://github.com/MWATelescope/Birli/issues/6>
    #[test]
    fn center_frequencies_mwalib() {
        let corr_ctx = get_mwa_legacy_context();

        let tmp_uvfits_file = NamedTempFile::new().unwrap();

        let vis_sel = VisSelection::from_mwalib(&corr_ctx).unwrap();

        let vis_ctx = VisContext::from_mwalib(
            &corr_ctx,
            &vis_sel.timestep_range,
            &vis_sel.coarse_chan_range,
            &vis_sel.baseline_idxs,
            1,
            1,
        );

        let array_pos = LatLngHeight {
            longitude_rad: COTTER_MWA_LONGITUDE_RADIANS,
            latitude_rad: COTTER_MWA_LATITUDE_RADIANS,
            height_metres: COTTER_MWA_HEIGHT_METRES,
        };

        let phase_centre = RADec::from_mwalib_phase_or_pointing(&corr_ctx.metafits_context);

        let (names, positions): (Vec<String>, Vec<XyzGeodetic>) = corr_ctx
            .metafits_context
            .antennas
            .iter()
            .map(|antenna| {
                let position_enh = ENH {
                    e: antenna.east_m,
                    n: antenna.north_m,
                    h: antenna.height_m,
                };
                let position = position_enh.to_xyz(array_pos.latitude_rad);
                (antenna.tile_name.clone(), position)
            })
            .unzip();

        let mut u = UvfitsWriter::from_marlu(
            tmp_uvfits_file.path(),
            &vis_ctx,
            array_pos,
            phase_centre,
            Duration::default(),
            None,
            names,
            positions,
            true,
            None,
        )
        .unwrap();

        // Create a blank array to store flags and visibilities
        let fine_chans_per_coarse = corr_ctx.metafits_context.num_corr_fine_chans_per_coarse;
        let mut jones_array = vis_sel.allocate_jones(fine_chans_per_coarse).unwrap();
        let mut flag_array = vis_sel.allocate_flags(fine_chans_per_coarse).unwrap();
        let mut weight_array = vis_sel.allocate_weights(fine_chans_per_coarse).unwrap();
        weight_array.fill(vis_ctx.weight_factor() as _);

        // read visibilities out of the gpubox files
        vis_sel
            .read_mwalib(&corr_ctx, jones_array.view_mut(), flag_array.view_mut())
            .unwrap();

        weight_array
            .iter_mut()
            .zip(flag_array.iter())
            .for_each(|(w, f)| {
                *w = if *f { -(*w).abs() } else { (*w).abs() };
            });

        u.write_vis(jones_array.view(), weight_array.view(), &vis_ctx)
            .unwrap();

        u.finalise().unwrap();

        let mut birli_fptr = fits_open!(&tmp_uvfits_file.path()).unwrap();

        let expected_center_freq = 229760000.;
        let expected_fine_chan_width = 640000.;

        let birli_vis_hdu = fits_open_hdu!(&mut birli_fptr, 0).unwrap();
        let birli_vis_freq: f64 =
            get_required_fits_key!(&mut birli_fptr, &birli_vis_hdu, "CRVAL4").unwrap();
        assert_abs_diff_eq!(birli_vis_freq, expected_center_freq);
        let birli_vis_width: f64 =
            get_required_fits_key!(&mut birli_fptr, &birli_vis_hdu, "CDELT4").unwrap();
        assert_abs_diff_eq!(birli_vis_width, expected_fine_chan_width);
        let birli_ant_hdu = fits_open_hdu!(&mut birli_fptr, 1).unwrap();
        let birli_ant_freq: f64 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "FREQ").unwrap();
        assert_abs_diff_eq!(birli_ant_freq, expected_center_freq);
    }

    /// This test ensures center frequencies are calculated correctly with frequency averaging.
    /// See: <https://github.com/MWATelescope/Birli/issues/6>
    #[test]
    fn avg_center_frequencies() {
        let corr_ctx = get_mwa_legacy_context();

        let tmp_uvfits_file = NamedTempFile::new().unwrap();

        let vis_sel = VisSelection::from_mwalib(&corr_ctx).unwrap();

        let (avg_time, avg_freq) = (1, 2);

        let vis_ctx = VisContext::from_mwalib(
            &corr_ctx,
            &vis_sel.timestep_range,
            &vis_sel.coarse_chan_range,
            &vis_sel.baseline_idxs,
            avg_time,
            avg_freq,
        );

        let array_pos = LatLngHeight {
            longitude_rad: COTTER_MWA_LONGITUDE_RADIANS,
            latitude_rad: COTTER_MWA_LATITUDE_RADIANS,
            height_metres: COTTER_MWA_HEIGHT_METRES,
        };

        let phase_centre = RADec::from_mwalib_phase_or_pointing(&corr_ctx.metafits_context);

        let (names, positions): (Vec<String>, Vec<XyzGeodetic>) = corr_ctx
            .metafits_context
            .antennas
            .iter()
            .map(|antenna| {
                let position_enh = ENH {
                    e: antenna.east_m,
                    n: antenna.north_m,
                    h: antenna.height_m,
                };
                let position = position_enh.to_xyz(array_pos.latitude_rad);
                (antenna.tile_name.clone(), position)
            })
            .unzip();

        let mut u = UvfitsWriter::from_marlu(
            tmp_uvfits_file.path(),
            &vis_ctx,
            array_pos,
            phase_centre,
            Duration::default(),
            None,
            names,
            positions,
            true,
            None,
        )
        .unwrap();

        // Create a blank array to store flags and visibilities
        let fine_chans_per_coarse = corr_ctx.metafits_context.num_corr_fine_chans_per_coarse;
        let mut flag_array = vis_sel.allocate_flags(fine_chans_per_coarse).unwrap();
        let mut jones_array = vis_sel.allocate_jones(fine_chans_per_coarse).unwrap();
        let mut weight_array = vis_sel.allocate_weights(fine_chans_per_coarse).unwrap();
        weight_array.fill(vis_ctx.weight_factor() as _);

        // read visibilities out of the gpubox files
        vis_sel
            .read_mwalib(&corr_ctx, jones_array.view_mut(), flag_array.view_mut())
            .unwrap();

        weight_array
            .iter_mut()
            .zip(flag_array.iter())
            .for_each(|(w, f)| {
                *w = if *f { -(*w).abs() } else { (*w).abs() };
            });

        u.write_vis(jones_array.view(), weight_array.view(), &vis_ctx)
            .unwrap();

        u.finalise().unwrap();

        let mut birli_fptr = fits_open!(&tmp_uvfits_file.path()).unwrap();

        let expected_center_freq = (229760000. + 230400000.) / 2.;
        let expected_fine_chan_width = 1280000.;

        let birli_vis_hdu = fits_open_hdu!(&mut birli_fptr, 0).unwrap();
        let birli_vis_freq: f64 =
            get_required_fits_key!(&mut birli_fptr, &birli_vis_hdu, "CRVAL4").unwrap();
        assert_abs_diff_eq!(birli_vis_freq, expected_center_freq);
        let birli_vis_width: f64 =
            get_required_fits_key!(&mut birli_fptr, &birli_vis_hdu, "CDELT4").unwrap();
        assert_abs_diff_eq!(birli_vis_width, expected_fine_chan_width);
        let birli_ant_hdu = fits_open_hdu!(&mut birli_fptr, 1).unwrap();
        let birli_ant_freq: f64 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "FREQ").unwrap();
        assert_abs_diff_eq!(birli_ant_freq, expected_center_freq);
    }

    /// Tests for AIPS 117 compliance.
    /// See <https://github.com/MWATelescope/Birli/issues/9>
    /// and <ftp://ftp.aoc.nrao.edu/pub/software/aips/TEXT/PUBL/AIPSMEM117.PS>
    #[test]
    #[allow(clippy::cognitive_complexity)]
    fn aips_117() {
        let corr_ctx = get_mwa_legacy_context();

        let tmp_uvfits_file = NamedTempFile::new().unwrap();

        let vis_sel = VisSelection::from_mwalib(&corr_ctx).unwrap();

        let vis_ctx = VisContext::from_mwalib(
            &corr_ctx,
            &vis_sel.timestep_range,
            &vis_sel.coarse_chan_range,
            &vis_sel.baseline_idxs,
            1,
            1,
        );

        let array_pos = LatLngHeight {
            longitude_rad: COTTER_MWA_LONGITUDE_RADIANS,
            latitude_rad: COTTER_MWA_LATITUDE_RADIANS,
            height_metres: COTTER_MWA_HEIGHT_METRES,
        };

        let phase_centre = RADec::from_mwalib_phase_or_pointing(&corr_ctx.metafits_context);

        let (names, positions): (Vec<String>, Vec<XyzGeodetic>) = corr_ctx
            .metafits_context
            .antennas
            .iter()
            .map(|antenna| {
                let position_enh = ENH {
                    e: antenna.east_m,
                    n: antenna.north_m,
                    h: antenna.height_m,
                };
                let position = position_enh.to_xyz(array_pos.latitude_rad);
                (antenna.tile_name.clone(), position)
            })
            .unzip();

        let obs_name = &corr_ctx.metafits_context.obs_name;
        let field_name = match obs_name.rsplit_once('_') {
            Some((field_name, _)) => field_name.to_string(),
            None => obs_name.clone(),
        };

        let mut u = UvfitsWriter::from_marlu(
            tmp_uvfits_file.path(),
            &vis_ctx,
            array_pos,
            phase_centre,
            Duration::default(),
            Some(&field_name),
            names,
            positions,
            true,
            None,
        )
        .unwrap();

        // Create a blank array to store flags and visibilities
        let fine_chans_per_coarse = corr_ctx.metafits_context.num_corr_fine_chans_per_coarse;
        let mut flag_array = vis_sel.allocate_flags(fine_chans_per_coarse).unwrap();
        let mut jones_array = vis_sel.allocate_jones(fine_chans_per_coarse).unwrap();
        let mut weight_array = vis_sel.allocate_weights(fine_chans_per_coarse).unwrap();
        weight_array.fill(vis_ctx.weight_factor() as _);

        // read visibilities out of the gpubox files
        vis_sel
            .read_mwalib(&corr_ctx, jones_array.view_mut(), flag_array.view_mut())
            .unwrap();

        weight_array
            .iter_mut()
            .zip(flag_array.iter())
            .for_each(|(w, f)| {
                *w = if *f { -(*w).abs() } else { (*w).abs() };
            });

        u.write_vis(jones_array.view(), weight_array.view(), &vis_ctx)
            .unwrap();

        u.finalise().unwrap();

        let mut birli_fptr = fits_open!(&tmp_uvfits_file.path()).unwrap();

        // /////////// //
        // PRIMARY HDU //
        // /////////// //

        let birli_vis_hdu = fits_open_hdu!(&mut birli_fptr, 0).unwrap();

        // -> OBJECT
        let birli_vis_object: String =
            get_required_fits_key!(&mut birli_fptr, &birli_vis_hdu, "OBJECT").unwrap();
        assert_eq!(birli_vis_object, "ForA");
        // -> TELESCOP
        let birli_vis_telescop: String =
            get_required_fits_key!(&mut birli_fptr, &birli_vis_hdu, "TELESCOP").unwrap();
        assert_eq!(birli_vis_telescop, "MWA");
        // -> INSTRUME
        let birli_vis_instrume: String =
            get_required_fits_key!(&mut birli_fptr, &birli_vis_hdu, "INSTRUME").unwrap();
        assert_eq!(birli_vis_instrume, "MWA");
        // -> DATE-OBS
        // ---> in AIPS117:
        // -----> on page 12: "The value of the RDATE parameter will be the date for which the time
        //  system parameters GSTIA0, DECPDY, and IATUTC apply.
        //  If the table contains orbital parameters for orbiting antennæ, this keyword also
        //  designates the epoch for the orbital parameters.
        //  (This is copy-pasted twice)
        // -----> on page 85 onwards, all examples show YYYY-MM-DD format
        // ---> in Cotter, it is given in ISO8601 (YYYY-MM-DDTHH:mm:ss) with time fixed to 00:00:00.
        // TODO: determine whether this field should have the time.
        // let birli_vis_date_obs: String =
        // get_required_fits_key!(&mut birli_fptr, &birli_vis_hdu, "DATE-OBS").unwrap();
        // assert_eq!(birli_vis_date_obs, "2017-12-01T14:54:38");

        // -> DATE-MAP - File processing date
        // ---> not in Cotter, not mandatory, so not written
        // -> BSCALE
        let birli_ant_bscale: f32 =
            get_required_fits_key!(&mut birli_fptr, &birli_vis_hdu, "BSCALE").unwrap();
        assert_abs_diff_eq!(birli_ant_bscale, 1.);
        // -> BUNIT - units,
        // ---> not in Cotter, not mandatory, so not written
        // let birli_ant_bunit: String =
        // get_required_fits_key!(&mut birli_fptr, &birli_vis_hdu, "BUNIT").unwrap();
        // -> EQUINOX - Equinox of source coordinates and uvw
        // ---> not in Cotter, not mandatory, so not written
        // -> ALTRPIX - Reference pixel for velocity
        // ---> not in Cotter, not mandatory, so not written

        // /////////// //
        // ANTENNA HDU //
        // /////////// //

        let birli_ant_hdu = fits_open_hdu!(&mut birli_fptr, 1).unwrap();

        // -> EXTVER
        // ---> in AIPS117:
        // -----> on page 12, it's "Subarray number", type I
        // -----> on page 84 onwards, all examples say "Version number of table"
        // ---> in pyuvdata is 1, presumably since we're only writing a single
        //   AIPS_AN version and someone assumed it was 1 indexed
        // ---> @derwentx: I'm pretty sure the wrong description was pasted into
        // EXTVER, and it's incorrectly being used as subarray number, when it
        // should just be the version number of the table.
        let birli_ant_extver: i32 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "EXTVER").unwrap();
        assert_eq!(birli_ant_extver, 1);
        // -> ARRAY{X|Y|Z} = coordinate of array center (meters)
        let birli_ant_arrayx: f32 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "ARRAYX").unwrap();
        assert_abs_diff_eq!(birli_ant_arrayx, -2_559_453.3);
        let birli_ant_arrayy: f32 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "ARRAYY").unwrap();
        assert_abs_diff_eq!(birli_ant_arrayy, 5_095_371.5);
        let birli_ant_arrayz: f32 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "ARRAYZ").unwrap();
        assert_abs_diff_eq!(birli_ant_arrayz, -2_849_056.8);
        // -> GSTIAO = GST at 0h on reference date (degrees)
        // ---> our value is out from cotter's by about 5e-2. Not sure if this is an issue.
        // ---> notes from @mkolopanis: this one depends on your RDATE but I'm not 100% sure what
        //   sets the RDATE for our kind of data. We just use 0 to spoof this because we don't
        //   directly use it in any of our calculations.
        let birli_ant_gstia0: f32 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "GSTIA0").unwrap();
        assert_abs_diff_eq!(birli_ant_gstia0, 70.044_16, epsilon = 5e-2);
        // -> DEGPDY = Earth’s rotation rate (degrees/day)
        let birli_ant_degpdy: f32 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "DEGPDY").unwrap();
        assert_abs_diff_eq!(birli_ant_degpdy, 360.985);
        // -> FREQ = Reference frequency (Hz)
        // ---> Cotter-calculated value was slightly incorrect because of
        //   https://github.com/MWATelescope/Birli/issues/6
        let birli_ant_freq: f32 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "FREQ").unwrap();
        assert_abs_diff_eq!(birli_ant_freq, 229760000.);
        // -> RDATE = Reference date
        // ---> in AIPS117:
        // -----> on page 12: "The value of the RDATE parameter will be the date for which the time
        //  system parameters GSTIA0, DECPDY, and IATUTC apply.
        //  If the table contains orbital parameters for orbiting antennæ, this keyword also
        //  designates the epoch for the orbital parameters.
        //  (This is copy-pasted twice)
        // -----> on page 85 onwards, all examples show YYYY-MM-DD format
        // ---> in Cotter, it is given in ISO8601 (YYYY-MM-DDTHH:mm:ss) with time fixed to 00:00:00.
        let birli_ant_rdate: String =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "RDATE").unwrap();
        assert_eq!(birli_ant_rdate, "2017-12-01T00:00:00.0");
        // -> POLAR{X|Y} = coordinate of North Pole (arc seconds)
        // ---> notes from @mkolopanis: 0 makes sense here I think. Unless there's an offset from
        //   North Pole in images.
        let birli_ant_polarx: f32 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "POLARX").unwrap();
        assert_abs_diff_eq!(birli_ant_polarx, 0.);
        let birli_ant_polary: f32 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "POLARX").unwrap();
        assert_abs_diff_eq!(birli_ant_polary, 0.);
        // -> UT1UTC = UT1 - UTC (sec)
        let birli_ant_ut1utc: f32 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "UT1UTC").unwrap();
        assert_abs_diff_eq!(birli_ant_ut1utc, 0.);
        // -> DATUTC = "time system - UTC (sec)" (huh)
        // ---> notes from @mkolopanis: would 0 if your TIMESYS is UTC. We assume UTC ourselves so
        //   it is always 0
        let birli_ant_datutc: f32 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "DATUTC").unwrap();
        assert_abs_diff_eq!(birli_ant_datutc, 0.);
        // -> IATUTC = IAT - UTC (sec), the number of leap seconds at RDATE.
        // ---> Cotter hard-codes 33, but TAI - UTC was 37 s on 2017-12-01.
        let birli_ant_iatutc: f32 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "IATUTC").unwrap();
        assert_abs_diff_eq!(birli_ant_iatutc, 37.);

        // -> TIMSYS/TIMESYS "Time system"
        // ---> in AIPS117:
        // -----> on page 12 it's listed as `TIMESYS`, type A in Mandatory keywords
        // -----> on page 13 it's Time system. The TIMSYS keyword shall specify the time system used
        //        for the array. It shall either have the value ’IAT’, denoting international atomic
        //        time, or the value ’UTC’, denoting coordinated universal time. This indicates
        //        whether the zero hour for the TIME parameter in the UV DATA table is midnight IAT
        //        or midnight UTC.
        // -----> on page 87, it's `TIMSYS` in an example
        // ---> in CASA it's `TIMSYS`
        // ---> in pyuvdata: they look for both
        // ---> in Cotter it's `TIMSYS`
        // So ¯\_(ツ)_/¯
        let birli_ant_timesys: String =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "TIMESYS").unwrap();
        assert_eq!(birli_ant_timesys, "UTC");
        let birli_ant_timsys: String =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "TIMSYS").unwrap();
        assert_eq!(birli_ant_timsys, "UTC");
        // -> ARRNAM
        let birli_ant_timsys: String =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "ARRNAM").unwrap();
        assert_eq!(birli_ant_timsys, "MWA");
        // -> XYZHAND
        // ---> Birli assumes the station coordinates are "right handed".
        let birli_ant_frame: String =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "XYZHAND").unwrap();
        assert_eq!(birli_ant_frame, "RIGHT");
        // -> FRAME - Coordinate frame
        // ---> in AIPS117: The value of the FRAME keyword shall be a string that identifies the
        //  coordinate system used for antenna coordinates. At present, only one value of the FRAME
        //  keyword has been defined (’ITRF’), although ’????’ is widely used to reflect ignorance.
        // ---> notes from @mkolopanis: the "FRAME" keyword in particular in the "AIPS AN" table is
        //   important to know which frame the antenna positions are recorded in.
        let birli_ant_frame: String =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "FRAME").unwrap();
        assert_eq!(birli_ant_frame, "ITRF");
        // -> NUMORB - Number orbital parameters in table (norb)
        let birli_ant_numorb: i32 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "NUMORB").unwrap();
        assert_eq!(birli_ant_numorb, 0);
        // -> NO_IF - Number IFs (nIF)
        // ---> in AIPS117: The value of the NO IF keyword shall specify the number of spectral
        //  windows (IFs) in the data set. In the antenna file, this controls the dimension of the
        //  polarization calibration value column.
        // ---> in Cotter, this is not used.
        // ---> notes from @mkolopanis: we handle NO_IF as the number of independent spectral
        //  windows. I can see how you could interpret each coarse band as its own spectral window.
        // We just view the full band as a single window since it is contiguous with all coarse
        // bands present. The idea of multiple spectral windows I think is more common for things
        // like the VLA when you observe in multiple bands that do not form a contiguous frequency
        // band if concatenated.
        let birli_ant_no_if: i32 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "NO_IF").unwrap();
        assert_eq!(birli_ant_no_if, 1);
        // -> NOPCAL - Number of polarization calibration values / IF (npcal)
        let birli_ant_nopcal: i32 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "NOPCAL").unwrap();
        assert_eq!(birli_ant_nopcal, 3);
        // -> POLTYPE - Type of polarization calibration
        // ---> If the table contains information about the polarization characteristics of
        //  the feeds, then the feed parametrization that is used shall be indicated by the value of
        //  the POLTYPE keyword, as given in Table 9.
        // ---> not used.
        // let birli_ant_poltype: i32 =
        //     get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "POLTYPE").unwrap();

        // -> FREQID - Frequency setup number
        let birli_ant_freqid: i32 =
            get_required_fits_key!(&mut birli_fptr, &birli_ant_hdu, "FREQID").unwrap();
        assert_eq!(birli_ant_freqid, -1);
    }

    /// Tests for Comments
    #[test]
    fn comments() {
        let corr_ctx = get_mwa_legacy_context();

        let tmp_uvfits_file = NamedTempFile::new().unwrap();

        let vis_ctx = VisContext::from_mwalib(&corr_ctx, &(0..1), &(0..1), &[0], 1, 1);

        let array_pos = LatLngHeight {
            longitude_rad: COTTER_MWA_LONGITUDE_RADIANS,
            latitude_rad: COTTER_MWA_LATITUDE_RADIANS,
            height_metres: COTTER_MWA_HEIGHT_METRES,
        };

        let history = History {
            application: Some("Cotter MWA preprocessor"),
            cmd_line: Some(
                "cotter \"-m\" \"tests/data/1196175296_mwa_ord/1196175296.cotter.me\
                tafits\" \"-o\" \"tests/data/1196175296_mwa_ord/1196175296.uvfits\" \"-allowmi\
                ssing\" \"-edgewidth\" \"0\" \"-endflag\" \"0\" \"-initflag\" \"0\" \"-noantennaprunin\
                g\" \"-nocablelength\" \"-noflagautos\" \"-noflagdcchannels\" \"-nogeom\" \"-nosbg\
                ains\" \"-sbpassband\" \"tests/data/subband-passband-2ch-unitary.txt\" \"-sbst\
                art\" \"1\" \"-sbcount\" \"2\" \"-nostats\" \"-flag-strategy\" \"/usr/local/share/ao\
                flagger/strategies/mwa-default.lua\" \"tests/data/1196175296_mwa_ord/11961\
                75296_20171201145440_gpubox01_00.fits\" \"tests/data/1196175296_mwa_ord/11\
                96175296_20171201145440_gpubox02_00.fits\" \"tests/data/1196175296_mwa_ord\
                /1196175296_20171201145540_gpubox01_01.fits\" \"tests/data/1196175296_mwa_\
                ord/1196175296_20171201145540_gpubox02_01.fits\""
            ),
            message: None
        };

        let (names, positions): (Vec<String>, Vec<XyzGeodetic>) = corr_ctx
            .metafits_context
            .antennas
            .iter()
            .map(|antenna| {
                let position_enh = ENH {
                    e: antenna.east_m,
                    n: antenna.north_m,
                    h: antenna.height_m,
                };
                let position = position_enh.to_xyz(array_pos.latitude_rad);
                (antenna.tile_name.clone(), position)
            })
            .unzip();

        let mut u = UvfitsWriter::from_marlu(
            tmp_uvfits_file.path(),
            &vis_ctx,
            array_pos,
            RADec::from_mwalib_phase_or_pointing(&corr_ctx.metafits_context),
            Duration::default(),
            Some(&corr_ctx.metafits_context.obs_name),
            names,
            positions,
            true,
            Some(&history),
        )
        .unwrap();
        for _timestep_index in 0..vis_ctx.num_sel_timesteps {
            for (baseline_index, (tile1, tile2)) in vis_ctx.sel_baselines.iter().enumerate() {
                u.write_vis_row(
                    UVW::default(),
                    *tile1,
                    *tile2,
                    vis_ctx.start_timestamp,
                    (baseline_index..baseline_index + vis_ctx.num_sel_chans)
                        .map(|int| int as f32)
                        .collect::<Vec<_>>()
                        .as_slice(),
                )
                .unwrap();
            }
        }
        u.finalise().unwrap();

        // Reading out a block of COMMENT strings out a fits file, the dirty way.
        fn read_comment_block(f: &mut std::fs::File) -> String {
            let mut buf = [0u8; 80];
            let mut found_comment_block = false;
            let mut comment_block = String::new();
            for _ in 0..100 {
                f.read_exact(&mut buf).unwrap();
                let s = std::str::from_utf8(&buf).unwrap();
                if s.starts_with("COMMENT ") {
                    found_comment_block = true;
                    comment_block.push_str(s.split_at(8).1);
                } else if found_comment_block {
                    break;
                }
            }
            comment_block
        }
        let mut birli_file = std::fs::File::open(tmp_uvfits_file.path()).unwrap();
        let first_birli_comment = read_comment_block(&mut birli_file);
        let second_birli_comment = read_comment_block(&mut birli_file);
        let mut cotter_file = std::fs::File::open(tmp_uvfits_file.path()).unwrap();
        let first_cotter_comment = read_comment_block(&mut cotter_file);
        let second_cotter_comment = read_comment_block(&mut cotter_file);

        assert_eq!(first_birli_comment, first_cotter_comment);
        assert_eq!(second_birli_comment, second_cotter_comment);
    }

    #[test]
    fn test_new_uvfits_with_and_without_inttim() {
        let tmp_uvfits_file = NamedTempFile::new().unwrap();
        let num_timesteps = 1;
        let num_baselines = 3;
        let num_chans = 2;
        let obsid = 1065880128;
        let start_epoch = Epoch::from_gpst_seconds(obsid as f64);

        let names = vec!["Tile1".into(), "Tile2".into(), "Tile3".into()];
        let positions: Vec<XyzGeodetic> = (0..names.len())
            .map(|i| XyzGeodetic {
                x: i as f64,
                y: i as f64 * 2.0,
                z: i as f64 * 3.0,
            })
            .collect();

        let mut u = UvfitsWriter::new(
            tmp_uvfits_file.path(),
            num_timesteps,
            num_baselines,
            num_chans,
            start_epoch,
            None,
            40e3,
            170e6,
            3,
            RADec::from_degrees(0.0, 60.0),
            Some("test"),
            LatLngHeight::mwa(),
            names.clone(),
            positions.clone(),
            Duration::default(),
            true,
            None,
        )
        .unwrap();

        let tmp_uvfits_file2 = NamedTempFile::new().unwrap();
        let mut u2 = UvfitsWriter::new(
            tmp_uvfits_file2.path(),
            num_timesteps,
            num_baselines,
            num_chans,
            start_epoch,
            Some(Duration::from_seconds(2.0)),
            40e3,
            170e6,
            3,
            RADec::from_degrees(0.0, 60.0),
            Some("test"),
            LatLngHeight::mwa(),
            names,
            positions,
            Duration::default(),
            true,
            None,
        )
        .unwrap();

        for _timestep_index in 0..num_timesteps {
            for baseline_index in 0..num_baselines {
                let (tile1, tile2) = match baseline_index {
                    0 => (0, 1),
                    1 => (0, 2),
                    2 => (1, 2),
                    _ => unreachable!(),
                };

                u.write_vis_row(
                    UVW::default(),
                    tile1,
                    tile2,
                    start_epoch,
                    (baseline_index..baseline_index + num_chans)
                        .map(|int| int as f32)
                        .collect::<Vec<_>>()
                        .as_slice(),
                )
                .unwrap();
                u2.write_vis_row(
                    UVW::default(),
                    tile1,
                    tile2,
                    start_epoch,
                    (baseline_index..baseline_index + num_chans)
                        .map(|int| int as f32)
                        .collect::<Vec<_>>()
                        .as_slice(),
                )
                .unwrap();
            }
        }

        u.finalise().unwrap();
        u2.finalise().unwrap();

        // Now compare.
        let mut no_inttim = fits_open!(tmp_uvfits_file.path()).unwrap();
        let no_inttim_hdu = fits_open_hdu!(&mut no_inttim, 0).unwrap();
        let mut inttim = fits_open!(tmp_uvfits_file2.path()).unwrap();
        let inttim_hdu = fits_open_hdu!(&mut inttim, 0).unwrap();

        let no_inttim_pcount: usize =
            get_required_fits_key!(&mut no_inttim, &no_inttim_hdu, "PCOUNT").unwrap();
        let inttim_pcount: usize =
            get_required_fits_key!(&mut inttim, &inttim_hdu, "PCOUNT").unwrap();
        assert_ne!(no_inttim_pcount, inttim_pcount);
        assert_eq!(no_inttim_pcount, GROUP_PARAMS.len() - 1);
        assert_eq!(inttim_pcount, GROUP_PARAMS.len());

        let mut no_inttim_group_params: Vec<f32> = vec![0.0; GROUP_PARAMS.len() - 1];
        let mut inttim_group_params: Vec<f32> = vec![0.0; GROUP_PARAMS.len()];
        let mut status = 0;

        unsafe {
            // ffggpe = fits_read_grppar_flt
            fitsio_sys::ffggpe(
                no_inttim.as_raw(), /* I - FITS file pointer                       */
                1,                  /* I - group to read (1 = 1st group)           */
                1,                  /* I - first vector element to read (1 = 1st)  */
                no_inttim_group_params.len() as i64, /* I - number of values to read                */
                no_inttim_group_params.as_mut_ptr(), /* O - array of values that are returned       */
                &mut status, /* IO - error status                           */
            );
            fits_check_status(status).unwrap();
            // ffggpe = fits_read_grppar_flt
            fitsio_sys::ffggpe(
                inttim.as_raw(),                  /* I - FITS file pointer                       */
                1,                                /* I - group to read (1 = 1st group)           */
                1,                                /* I - first vector element to read (1 = 1st)  */
                inttim_group_params.len() as i64, /* I - number of values to read                */
                inttim_group_params.as_mut_ptr(), /* O - array of values that are returned       */
                &mut status,                      /* IO - error status                           */
            );
            fits_check_status(status).unwrap();
        }

        let mut i_no_inttim = 0;
        let mut i_inttim = 0;
        for param in GROUP_PARAMS {
            if param == "INTTIM" {
                assert!(abs_diff_eq!(
                    inttim_group_params[i_no_inttim],
                    2.0,
                    epsilon = f32::EPSILON
                ));
                i_inttim += 1;
                continue;
            } else {
                assert!(abs_diff_eq!(
                    no_inttim_group_params[i_no_inttim],
                    inttim_group_params[i_inttim],
                    epsilon = f32::EPSILON
                ));
            }
            i_inttim += 1;
            i_no_inttim += 1;
        }
    }

    /// The primary header says how many timesteps the file has (`NSCANS`) and,
    /// when the time resolution is known, how long each is (`INTTIME`).
    /// See: <https://github.com/MWATelescope/Marlu/issues/2>
    #[test]
    fn test_new_uvfits_has_nscans_and_inttime() {
        let num_timesteps = 3;
        let num_baselines = 3;
        let num_chans = 2;
        let start_epoch = Epoch::from_gpst_seconds(1065880128.0);
        let names: Vec<String> = vec!["Tile1".into(), "Tile2".into(), "Tile3".into()];
        let positions = vec![XyzGeodetic::default(); names.len()];

        for time_resolution in [None, Some(Duration::from_milliseconds(500.))] {
            let tmp_uvfits_file = NamedTempFile::new().unwrap();
            let mut u = UvfitsWriter::new(
                tmp_uvfits_file.path(),
                num_timesteps,
                num_baselines,
                num_chans,
                start_epoch,
                time_resolution,
                40e3,
                170e6,
                1,
                RADec::from_degrees(0.0, 60.0),
                Some("test"),
                LatLngHeight::mwa(),
                names.clone(),
                positions.clone(),
                Duration::default(),
                true,
                None,
            )
            .unwrap();
            for timestep_index in 0..num_timesteps {
                let epoch = start_epoch + Duration::from_milliseconds(500.) * timestep_index as f64;
                for (tile1, tile2) in [(0, 1), (0, 2), (1, 2)] {
                    u.write_vis_row(UVW::default(), tile1, tile2, epoch, &[0.0; 24])
                        .unwrap();
                }
            }
            u.finalise().unwrap();

            let mut fptr = fits_open!(tmp_uvfits_file.path()).unwrap();
            let hdu = fits_open_hdu!(&mut fptr, 0).unwrap();
            let nscans: usize = get_required_fits_key!(&mut fptr, &hdu, "NSCANS").unwrap();
            assert_eq!(nscans, num_timesteps);
            // every timestep has the same number of rows
            let gcount: usize = get_required_fits_key!(&mut fptr, &hdu, "GCOUNT").unwrap();
            assert_eq!(gcount, nscans * num_baselines);
            let inttime: Option<f64> = get_optional_fits_key!(&mut fptr, &hdu, "INTTIME").unwrap();
            assert_eq!(inttime, time_resolution.map(|t| t.to_seconds()));
        }
    }

    /// A writer of a file with three antennas and five channels, for the
    /// tests of the optional metadata.
    fn new_metadata_test_writer(path: &Path, time_resolution: Option<Duration>) -> UvfitsWriter {
        let names: Vec<String> = vec!["Tile1".into(), "Tile2".into(), "Tile3".into()];
        let positions = vec![XyzGeodetic::default(); names.len()];
        UvfitsWriter::new(
            path,
            2,
            3,
            5,
            Epoch::from_gpst_seconds(1065880128.0),
            time_resolution,
            40e3,
            170e6,
            2,
            RADec::from_degrees(0.0, 60.0),
            Some("test"),
            LatLngHeight::mwa(),
            names,
            positions,
            Duration::default(),
            true,
            None,
        )
        .unwrap()
    }

    /// Write every row of a [`new_metadata_test_writer`] file and finish it.
    fn finish_metadata_test_writer(mut u: UvfitsWriter) {
        let start_epoch = Epoch::from_gpst_seconds(1065880128.0);
        for timestep_index in 0..2 {
            let epoch = start_epoch + Duration::from_seconds(2.0) * timestep_index as f64;
            for (tile1, tile2) in [(0, 1), (0, 2), (1, 2)] {
                u.write_vis_row(UVW::default(), tile1, tile2, epoch, &[0.0; 60])
                    .unwrap();
            }
        }
        u.finalise().unwrap();
    }

    /// The beamformer delays and the coarse channels go in the primary header
    /// under their metafits names, however long the values are.
    #[test]
    fn test_uvfits_delays_and_coarse_chans() {
        let coarse_chans: Vec<usize> = (131..155).collect();
        for (delays, coarse_chans, centre) in [
            (vec![0_u32; 16], coarse_chans.as_slice(), Some(143)),
            (vec![3, 2, 1, 0], &[][..], None),
        ] {
            let tmp_uvfits_file = NamedTempFile::new().unwrap();
            let u = new_metadata_test_writer(tmp_uvfits_file.path(), None)
                .with_delays(&delays)
                .unwrap()
                .with_coarse_chans(coarse_chans)
                .unwrap()
                // a second call replaces the first
                .with_coarse_chans(coarse_chans)
                .unwrap();
            finish_metadata_test_writer(u);

            let mut fptr = fits_open!(tmp_uvfits_file.path()).unwrap();
            let hdu = fits_open_hdu!(&mut fptr, 0).unwrap();
            let written: String =
                get_required_fits_key_long_string!(&mut fptr, &hdu, "DELAYS").unwrap();
            assert_eq!(written, delays.iter().join(","));
            let written: Option<String> =
                get_optional_fits_key_long_string!(&mut fptr, &hdu, "CHANNELS").unwrap();
            // cfitsio reads an empty string value as no value
            let expected = coarse_chans.iter().join(",");
            assert_eq!(written.unwrap_or_default(), expected);
            let written: Option<usize> =
                get_optional_fits_key!(&mut fptr, &hdu, "CENTCHAN").unwrap();
            assert_eq!(written, centre);
            // no flags were given, so there is no flag table
            assert!(fptr.hdu("AIPS FG").is_err());
        }
    }

    /// Read `nelem` values per row of an integer column of the current HDU.
    fn read_int_col(fptr: &mut FitsFile, col: i32, num_rows: usize, nelem: usize) -> Vec<i32> {
        let mut values = vec![0_i32; num_rows * nelem];
        let mut status = 0;
        unsafe {
            // ffgcvk = fits_read_col_int
            fitsio_sys::ffgcvk(
                fptr.as_raw(),
                col,
                1,
                1,
                values.len() as i64,
                0,
                values.as_mut_ptr(),
                std::ptr::null_mut(),
                &mut status,
            );
        }
        fits_check_status(status).unwrap();
        values
    }

    /// Flagged antennas and channels go in an AIPS FG table after the antenna
    /// table.
    #[test]
    fn test_uvfits_flag_table() {
        // (time resolution, antenna flags, channel flags, expected ANTS,
        // expected CHANS, expected TIME RANGE in seconds from the first
        // timestep)
        type Case = (
            Option<Duration>,
            Option<Vec<bool>>,
            Option<Vec<bool>>,
            Vec<i32>,
            Vec<i32>,
            Option<[f64; 2]>,
        );
        let cases: [Case; 4] = [
            (
                Some(Duration::from_seconds(2.0)),
                Some(vec![false, true, true]),
                Some(vec![true, false, false, true, true]),
                vec![2, 0, 3, 0, 0, 0, 0, 0],
                vec![0, 0, 0, 0, 1, 1, 4, 5],
                Some([-2.0, 6.0]),
            ),
            (
                None,
                None,
                Some(vec![false, true, true, false, false]),
                vec![0, 0],
                vec![2, 3],
                None,
            ),
            (
                None,
                Some(vec![true, false, false]),
                None,
                vec![1, 0],
                vec![0, 0],
                None,
            ),
            // nothing is flagged: the table is there, and empty
            (
                None,
                Some(vec![false; 3]),
                Some(vec![false; 5]),
                vec![],
                vec![],
                None,
            ),
        ];
        for (time_resolution, antenna_flags, chan_flags, ants, chans, time_range_s) in cases {
            let tmp_uvfits_file = NamedTempFile::new().unwrap();
            let mut u = new_metadata_test_writer(tmp_uvfits_file.path(), time_resolution);
            if let Some(antenna_flags) = antenna_flags {
                u = u.with_antenna_flags(antenna_flags).unwrap();
            }
            if let Some(chan_flags) = chan_flags {
                u = u.with_chan_flags(chan_flags).unwrap();
            }
            finish_metadata_test_writer(u);

            let mut fptr = fits_open!(tmp_uvfits_file.path()).unwrap();
            // the flag table follows the antenna table
            let hdu = fits_open_hdu!(&mut fptr, 2).unwrap();
            let extname: String = get_required_fits_key!(&mut fptr, &hdu, "EXTNAME").unwrap();
            assert_eq!(extname, "AIPS FG");
            let extver: usize = get_required_fits_key!(&mut fptr, &hdu, "EXTVER").unwrap();
            assert_eq!(extver, 1);
            let num_rows: usize = get_required_fits_key!(&mut fptr, &hdu, "NAXIS2").unwrap();
            assert_eq!(num_rows, ants.len() / 2);

            // all sources, subarrays, frequency setups and spectral windows
            for (col, nelem) in [(1, 1), (2, 1), (3, 1), (6, 2)] {
                let values = read_int_col(&mut fptr, col, num_rows, nelem);
                assert_eq!(values, vec![0; num_rows * nelem]);
            }
            assert_eq!(read_int_col(&mut fptr, 4, num_rows, 2), ants);
            assert_eq!(read_int_col(&mut fptr, 7, num_rows, 2), chans);

            for row in 0..num_rows {
                let mut time_range = [0_f32; 2];
                let mut pols: [std::ffi::c_char; 4] = [0; 4];
                let mut status = 0;
                unsafe {
                    // ffgcve, ffgcx = fits_read_col_{flt,bit}
                    fitsio_sys::ffgcve(
                        fptr.as_raw(),
                        5,
                        row as i64 + 1,
                        1,
                        2,
                        0.0,
                        time_range.as_mut_ptr(),
                        std::ptr::null_mut(),
                        &mut status,
                    );
                    fitsio_sys::ffgcx(
                        fptr.as_raw(),
                        8,
                        row as i64 + 1,
                        1,
                        4,
                        pols.as_mut_ptr(),
                        &mut status,
                    );
                }
                fits_check_status(status).unwrap();
                // every polarisation
                assert_eq!(pols, [1; 4]);
                // days from midnight on the reference date
                let start_days = Epoch::from_gpst_seconds(1065880128.0)
                    .to_mjd_utc_days()
                    .fract();
                let expected = match time_range_s {
                    Some([start_s, end_s]) => {
                        [start_days + start_s / 86400.0, start_days + end_s / 86400.0]
                    }
                    None => [-1e6, 1e6],
                };
                assert_abs_diff_eq!(time_range[0] as f64, expected[0], epsilon = 1e-6);
                assert_abs_diff_eq!(time_range[1] as f64, expected[1], epsilon = 1e-6);
            }
            let reasons: Vec<String> = get_fits_col!(&mut fptr, &hdu, "REASON").unwrap();
            let num_ant_rows = ants.chunks(2).filter(|ants| ants[0] != 0).count();
            for (row, reason) in reasons.iter().enumerate() {
                let expected = if row < num_ant_rows {
                    "flagged antenna"
                } else {
                    "flagged channel"
                };
                assert_eq!(reason, expected);
            }
        }
    }

    /// One flag is needed per antenna and per channel.
    #[test]
    fn test_uvfits_flags_must_match_the_file() {
        let tmp_uvfits_file = NamedTempFile::new().unwrap();
        let result = new_metadata_test_writer(tmp_uvfits_file.path(), None)
            .with_antenna_flags(vec![true; 4]);
        let message = result.err().unwrap().to_string();
        assert!(message.contains("antenna_flags") && message.contains("expected 3, received 4"));

        let tmp_uvfits_file = NamedTempFile::new().unwrap();
        let result =
            new_metadata_test_writer(tmp_uvfits_file.path(), None).with_chan_flags(vec![true; 4]);
        let message = result.err().unwrap().to_string();
        assert!(message.contains("chan_flags") && message.contains("expected 5, received 4"));
    }

    /// The conventions are recorded natively (AIPS AN POLAA/POLAB) and in the
    /// marlu_* HIERARCH keywords, and the casacore frame negates the UVWs.
    #[test]
    fn test_uvfits_conventions() {
        use crate::convention::{PolConvention, UvwFrame, VisUnits};

        let num_timesteps = 1;
        let num_baselines = 3;
        let num_chans = 2;
        let start_epoch = Epoch::from_gpst_seconds(1065880128.0);
        let names: Vec<String> = vec!["Tile1".into(), "Tile2".into(), "Tile3".into()];
        let positions: Vec<XyzGeodetic> = (1..=names.len())
            .map(|i| XyzGeodetic {
                x: i as f64,
                y: i as f64 * 2.0,
                z: i as f64 * 3.0,
            })
            .collect();
        let corr_ctx = get_mwa_legacy_context();
        let vis_ctx =
            VisContext::from_mwalib(&corr_ctx, &(0..num_timesteps), &(0..1), &[0, 1, 2], 1, 1);

        let mut uvws = vec![];
        let vis = Array3::from_elem(
            (num_timesteps, num_chans, num_baselines),
            Jones::from([
                Complex::new(1.0, 2.0),
                Complex::new(3.0, 4.0),
                Complex::new(5.0, 6.0),
                Complex::new(7.0, 8.0),
            ]),
        );
        for (pol, frame, units) in [
            (PolConvention::MWA, UvwFrame::Hyperdrive, VisUnits::Uncalib),
            (PolConvention::IAU, UvwFrame::Casacore, VisUnits::Jy),
        ] {
            let tmp_uvfits_file = NamedTempFile::new().unwrap();
            let mut u = UvfitsWriter::new(
                tmp_uvfits_file.path(),
                num_timesteps,
                num_baselines,
                num_chans,
                start_epoch,
                None,
                40e3,
                170e6,
                3,
                RADec::from_degrees(0.0, 60.0),
                Some("test"),
                LatLngHeight::mwa(),
                names.clone(),
                positions.clone(),
                Duration::default(),
                true,
                None,
            )
            .unwrap()
            .with_vis_units(units)
            .unwrap()
            .with_conventions(pol, frame)
            .unwrap();
            u.write_vis(
                vis.view(),
                Array3::from_elem((num_timesteps, num_chans, num_baselines), 1.0).view(),
                &vis_ctx,
            )
            .unwrap();
            u.finalise().unwrap();
            drop(u);

            let mut f = fits_open!(tmp_uvfits_file.path()).unwrap();
            let hdu = fits_open_hdu!(&mut f, 0).unwrap();
            // The Stokes convention is only recorded with calibrated units:
            // pyuvdata refuses `POLCONV` on uncalibrated visibilities.
            let stokes: Option<String> = get_optional_fits_key!(&mut f, &hdu, "POLCONV").unwrap();
            let bunit: Option<String> = get_optional_fits_key!(&mut f, &hdu, "BUNIT").unwrap();
            let uvw_frame: String =
                get_required_fits_key!(&mut f, &hdu, "marlu_uvw_frame").unwrap();
            if units.is_calibrated() {
                assert_eq!(stokes, Some(pol.stokes.to_string()));
                assert_eq!(bunit, Some(units.to_string()));
            } else {
                assert_eq!(stokes, None);
                assert_eq!(bunit, None);
            }
            assert_eq!(uvw_frame, frame.to_string());

            // Group 2 is the first cross-correlation (group 1 is 0-0).
            let mut group_params: Vec<f32> = vec![0.0; GROUP_PARAMS.len() - 1];
            let mut data = [0.0f32; 3];
            let mut status = 0;
            let mut any_null = 0;
            unsafe {
                fitsio_sys::ffggpe(
                    f.as_raw(),
                    2,
                    1,
                    group_params.len() as i64,
                    group_params.as_mut_ptr(),
                    &mut status,
                );
                fitsio_sys::ffgpve(
                    f.as_raw(),
                    2,
                    1,
                    data.len() as i64,
                    0.0,
                    data.as_mut_ptr(),
                    &mut any_null,
                    &mut status,
                );
            }
            fits_check_status(status).unwrap();
            uvws.push(group_params[0..3].to_vec());
            // uvfits is always antenna1 - antenna2, so data in an antenna2 -
            // antenna1 frame are written conjugated.
            assert!((data[0] - 1.0).abs() < 1e-6, "{data:?}");
            assert!(
                (data[1] - 2.0 * frame.baseline_sign() as f32).abs() < 1e-6,
                "{data:?}"
            );

            let ant_hdu = fits_open_hdu!(&mut f, 1).unwrap();
            let pol_a: Vec<f32> = ant_hdu.read_col(&mut f, "POLAA").unwrap();
            let pol_b: Vec<f32> = ant_hdu.read_col(&mut f, "POLAB").unwrap();
            let [a, b] = pol.feed_angles_rad();
            assert!(pol_a
                .iter()
                .all(|v| (*v as f64 - a.to_degrees()).abs() < 1e-6));
            assert!(pol_b
                .iter()
                .all(|v| (*v as f64 - b.to_degrees()).abs() < 1e-6));
            let mount: Vec<i32> = ant_hdu.read_col(&mut f, "MNTSTA").unwrap();
            assert!(mount.iter().all(|m| *m == 6));
        }
        // Both antenna1 - antenna2, differing only slightly (apparent
        // sidereal time, aberration).
        assert!(uvws[0].iter().any(|u| u.abs() > 1e-9));
        for i in 0..3 {
            assert!(
                (uvws[0][i] - uvws[1][i]).abs() < 1e-3 * uvws[0][i].abs().max(1e-9),
                "{:?} vs {:?}",
                uvws[0],
                uvws[1]
            );
        }
    }

    #[test]
    fn test_new_uvfits_with_and_without_precession() {
        let tmp_uvfits_file = NamedTempFile::new().unwrap();
        let num_timesteps = 1;
        let num_baselines = 3;
        let num_chans = 2;
        let obsid = 1065880128;
        let start_epoch = Epoch::from_gpst_seconds(obsid as f64);

        let names = vec!["Tile1".into(), "Tile2".into(), "Tile3".into()];
        let positions: Vec<XyzGeodetic> = (1..=names.len())
            .map(|i| XyzGeodetic {
                x: i as f64,
                y: i as f64 * 2.0,
                z: i as f64 * 3.0,
            })
            .collect();

        let mut u = UvfitsWriter::new(
            tmp_uvfits_file.path(),
            num_timesteps,
            num_baselines,
            num_chans,
            start_epoch,
            None,
            40e3,
            170e6,
            3,
            RADec::from_degrees(0.0, 60.0),
            Some("test"),
            LatLngHeight::mwa(),
            names.clone(),
            positions.clone(),
            Duration::default(),
            true,
            None,
        )
        .unwrap();

        let tmp_uvfits_file2 = NamedTempFile::new().unwrap();
        let mut u2 = UvfitsWriter::new(
            tmp_uvfits_file2.path(),
            num_timesteps,
            num_baselines,
            num_chans,
            start_epoch,
            None,
            40e3,
            170e6,
            3,
            RADec::from_degrees(0.0, 60.0),
            Some("test"),
            LatLngHeight::mwa(),
            names,
            positions,
            Duration::default(),
            false,
            None,
        )
        .unwrap();

        let corr_ctx = get_mwa_legacy_context();
        let vis_ctx =
            VisContext::from_mwalib(&corr_ctx, &(0..num_timesteps), &(0..1), &[0, 1, 2], 1, 1);

        u.write_vis(
            Array3::default((num_timesteps, num_chans, num_baselines)).view(),
            Array3::default((num_timesteps, num_chans, num_baselines)).view(),
            &vis_ctx,
        )
        .unwrap();
        u2.write_vis(
            Array3::default((num_timesteps, num_chans, num_baselines)).view(),
            Array3::default((num_timesteps, num_chans, num_baselines)).view(),
            &vis_ctx,
        )
        .unwrap();

        u.finalise().unwrap();
        u2.finalise().unwrap();

        // Now compare.
        let mut precession = fits_open!(tmp_uvfits_file.path()).unwrap();
        let mut no_precession = fits_open!(tmp_uvfits_file2.path()).unwrap();

        let mut precession_group_params: Vec<f32> = vec![0.0; GROUP_PARAMS.len() - 1];
        let mut no_precession_group_params: Vec<f32> = vec![0.0; GROUP_PARAMS.len() - 1];
        let mut status = 0;

        unsafe {
            // ffggpe = fits_read_grppar_flt
            fitsio_sys::ffggpe(
                precession.as_raw(), /* I - FITS file pointer                       */
                2,                   /* I - group to read (1 = 1st group)           */
                1,                   /* I - first vector element to read (1 = 1st)  */
                precession_group_params.len() as i64, /* I - number of values to read                */
                precession_group_params.as_mut_ptr(), /* O - array of values that are returned       */
                &mut status, /* IO - error status                           */
            );
            fits_check_status(status).unwrap();
            // ffggpe = fits_read_grppar_flt
            fitsio_sys::ffggpe(
                no_precession.as_raw(), /* I - FITS file pointer                       */
                2,                      /* I - group to read (1 = 1st group)           */
                1,                      /* I - first vector element to read (1 = 1st)  */
                no_precession_group_params.len() as i64, /* I - number of values to read                */
                no_precession_group_params.as_mut_ptr(), /* O - array of values that are returned       */
                &mut status, /* IO - error status                           */
            );
            fits_check_status(status).unwrap();
        }
        for (i, &param) in GROUP_PARAMS.iter().enumerate() {
            match param {
                "INTTIM" | "UU" | "VV" => continue,
                _ => {
                    let diff = (precession_group_params[i] - no_precession_group_params[i]).abs();
                    assert!(
                        diff < f32::EPSILON,
                        "i: {}, param: {}, diff: {}",
                        i,
                        param,
                        diff
                    );
                }
            }
        }
    }

    #[test]
    fn test_encode_uvfits_baseline_256t() {
        // test hand calculated edge cases
        assert_eq!(encode_uvfits_baseline(1, 1), 257);
        assert_eq!(encode_uvfits_baseline(1, 2), 258);
        assert_eq!(encode_uvfits_baseline(1, 255), 511);
        assert_eq!(encode_uvfits_baseline(1, 256), 67840);
        assert_eq!(encode_uvfits_baseline(127, 127), 32639);
        assert_eq!(encode_uvfits_baseline(127, 255), 32767);
        assert_eq!(encode_uvfits_baseline(127, 256), 325888);
        assert_eq!(encode_uvfits_baseline(128, 128), 32896);
        assert_eq!(encode_uvfits_baseline(128, 255), 33023);
        assert_eq!(encode_uvfits_baseline(128, 256), 327936);
        assert_eq!(encode_uvfits_baseline(254, 254), 65278);
        assert_eq!(encode_uvfits_baseline(254, 255), 65279);
        assert_eq!(encode_uvfits_baseline(254, 256), 585984);
        assert_eq!(encode_uvfits_baseline(255, 255), 65535);
        assert_eq!(encode_uvfits_baseline(255, 256), 588032);
        assert_eq!(encode_uvfits_baseline(256, 256), 590080);
    }

    #[test]
    fn test_decode_uvfits_baseline_256t() {
        // Test hand calculated edge cases
        assert_eq!(decode_uvfits_baseline(257), (1, 1));
        assert_eq!(decode_uvfits_baseline(258), (1, 2));
        assert_eq!(decode_uvfits_baseline(511), (1, 255));
        assert_eq!(decode_uvfits_baseline(67840), (1, 256));
        assert_eq!(decode_uvfits_baseline(32639), (127, 127));
        assert_eq!(decode_uvfits_baseline(32767), (127, 255));
        assert_eq!(decode_uvfits_baseline(325888), (127, 256));
        assert_eq!(decode_uvfits_baseline(32896), (128, 128));
        assert_eq!(decode_uvfits_baseline(33023), (128, 255));
        assert_eq!(decode_uvfits_baseline(327936), (128, 256));
        assert_eq!(decode_uvfits_baseline(65278), (254, 254));
        assert_eq!(decode_uvfits_baseline(65279), (254, 255));
        assert_eq!(decode_uvfits_baseline(585984), (254, 256));
        assert_eq!(decode_uvfits_baseline(65535), (255, 255));
        assert_eq!(decode_uvfits_baseline(588032), (255, 256));
        assert_eq!(decode_uvfits_baseline(590080), (256, 256));
    }

    #[test]
    #[allow(clippy::identity_op)]
    fn test_encode_uvfits_baseline_miriad() {
        // Verify that encode_uvfits_baseline_miriad always uses the miriad
        // convention, even for antenna indices <= 255.
        assert_eq!(encode_uvfits_baseline_miriad(1, 1), 1 * 2048 + 1 + 65_536);
        assert_eq!(encode_uvfits_baseline_miriad(1, 2), 1 * 2048 + 2 + 65_536);
        assert_eq!(
            encode_uvfits_baseline_miriad(1, 255),
            1 * 2048 + 255 + 65_536
        );
        assert_eq!(
            encode_uvfits_baseline_miriad(1, 256),
            1 * 2048 + 256 + 65_536
        );
        // Same result as encode_uvfits_baseline for ant2 > 255:
        assert_eq!(
            encode_uvfits_baseline_miriad(1, 256),
            encode_uvfits_baseline(1, 256)
        );
        assert_eq!(
            encode_uvfits_baseline_miriad(256, 256),
            encode_uvfits_baseline(256, 256)
        );
        // But different for ant2 <= 255:
        assert_ne!(
            encode_uvfits_baseline_miriad(1, 255),
            encode_uvfits_baseline(1, 255)
        );
        assert_ne!(
            encode_uvfits_baseline_miriad(255, 255),
            encode_uvfits_baseline(255, 255)
        );
    }
}

#[test]
fn test_encode_decode_uvfits_all_baselines_128t() {
    // Test all baselines can be encoded then decoded correctly
    // MWAX 128T
    let n_ants: usize = 128;

    for ant1 in 1..=n_ants {
        for ant2 in ant1..=n_ants {
            let bl = encode_uvfits_baseline(ant1, ant2);
            let (a1, a2) = decode_uvfits_baseline(bl);
            assert_eq!(a1, ant1);
            assert_eq!(a2, ant2);
        }
    }
}

#[test]
fn test_encode_decode_uvfits_all_baselines_256t() {
    // Test all baselines can be encoded then decoded correctly
    // MWAX 256T
    let n_ants: usize = 256;

    for ant1 in 1..=n_ants {
        for ant2 in ant1..=n_ants {
            let bl = encode_uvfits_baseline(ant1, ant2);
            let (a1, a2) = decode_uvfits_baseline(bl);
            assert_eq!(a1, ant1);
            assert_eq!(a2, ant2);
        }
    }
}

#[test]
fn test_encode_decode_uvfits_all_baselines_264t() {
    // Test all baselines can be encoded then decoded correctly
    // MWAX 256T + 1 more receiver
    let n_ants: usize = 264;

    for ant1 in 1..=n_ants {
        for ant2 in ant1..=n_ants {
            let bl = encode_uvfits_baseline(ant1, ant2);
            let (a1, a2) = decode_uvfits_baseline(bl);
            assert_eq!(a1, ant1);
            assert_eq!(a2, ant2);
        }
    }
}

#[test]
fn test_encode_decode_uvfits_all_baselines_512t() {
    // Test all baselines can be encoded then decoded correctly
    // MWAX 512T (Phase 4(!))
    let n_ants: usize = 512;

    for ant1 in 1..=n_ants {
        for ant2 in ant1..=n_ants {
            let bl = encode_uvfits_baseline(ant1, ant2);
            let (a1, a2) = decode_uvfits_baseline(bl);
            assert_eq!(a1, ant1);
            assert_eq!(a2, ant2);
        }
    }
}

/// Tests verifying that the baseline encoding is compatible with pyuvdata's
/// max-baseline-based scheme selection.
///
/// pyuvdata decides which decoding convention to use for an *entire* file
/// based on the maximum baseline value it finds:
///   - `max_bl < 65536` → standard 256 encoding  (`bl = 256*ant1 + ant2`)
///   - `max_bl ≥ 65536` → miriad 2048 encoding   (`bl = 2048*ant1 + ant2 + 65536`)
///
/// Any file that mixes the two conventions will be decoded incorrectly.
#[cfg(test)]
fn pyuvdata_decode_baselines(baselines: &[usize]) -> Vec<(u64, u64)> {
    let max_bl = *baselines.iter().max().unwrap_or(&0);
    baselines
        .iter()
        .map(|&bl| {
            let bl = bl as u64;
            if max_bl < 65_536 {
                // standard 256 convention
                let ant2 = bl % 256;
                let ant1 = (bl - ant2) / 256;
                (ant1, ant2)
            } else {
                // miriad 2048 convention — use wrapping arithmetic to match
                // Python/numpy uint64 behaviour when bl < 65536 (underflow)
                let bl_adj = bl.wrapping_sub(65_536);
                let ant2 = bl_adj % 2048;
                let ant1 = bl_adj.wrapping_sub(ant2) / 2048;
                (ant1, ant2)
            }
        })
        .collect()
}

#[test]
fn test_encode_uvfits_baseline_miriad_all_256t_pyuvdata_compatible() {
    // For a 256T array, every baseline must use the miriad convention so that
    // pyuvdata sees a consistent encoding throughout the file.
    let n_ants: usize = 256;

    let mut baselines: Vec<usize> = Vec::new();
    for ant1 in 1..=n_ants {
        for ant2 in ant1..=n_ants {
            baselines.push(encode_uvfits_baseline_miriad(ant1, ant2));
        }
    }

    let decoded = pyuvdata_decode_baselines(&baselines);
    let mut idx = 0;
    for ant1 in 1..=n_ants {
        for ant2 in ant1..=n_ants {
            let (a1, a2) = decoded[idx];
            assert_eq!(
                a1, ant1 as u64,
                "ant1 mismatch for baseline ({ant1},{ant2}): got {a1}"
            );
            assert_eq!(
                a2, ant2 as u64,
                "ant2 mismatch for baseline ({ant1},{ant2}): got {a2}"
            );
            idx += 1;
        }
    }
}

#[test]
fn test_encode_uvfits_baseline_mixed_256t_pyuvdata_incompatible() {
    // The old encode_uvfits_baseline used standard for ant2 <= 255 and miriad
    // for ant2 > 255 in the same file. pyuvdata's max-baseline heuristic then
    // picks miriad for the whole file, breaking the standard-encoded rows.
    let n_ants: usize = 256;

    let mut baselines: Vec<usize> = Vec::new();
    for ant1 in 1..=n_ants {
        for ant2 in ant1..=n_ants {
            // old (broken) behaviour: uses standard for ant2 <= 255
            baselines.push(encode_uvfits_baseline(ant1, ant2));
        }
    }

    // At least one baseline should decode incorrectly (the ones that were
    // standard-encoded while pyuvdata uses miriad decode).
    let decoded = pyuvdata_decode_baselines(&baselines);
    let mut found_wrong = false;
    let mut idx = 0;
    for ant1 in 1..=n_ants {
        for ant2 in ant1..=n_ants {
            let (a1, a2) = decoded[idx];
            if a1 != ant1 as u64 || a2 != ant2 as u64 {
                found_wrong = true;
                break;
            }
            idx += 1;
        }
        if found_wrong {
            break;
        }
    }
    assert!(
        found_wrong,
        "Expected mixed encoding to produce incorrect results for pyuvdata, but all decoded correctly"
    );
}
