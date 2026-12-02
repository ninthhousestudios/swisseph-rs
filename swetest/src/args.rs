use std::path::PathBuf;

use swisseph::flags::CalcFlags;
use swisseph::types::{
    AstroModels, BiasModel, DeltaTModel, JplHorMode, JplHoraMode, NutationModel, PrecessionModel,
    SiderealTimeModel,
};
use swisseph::{Body, EphemerisConfig, EphemerisSource, TopoPosition};

const PLSEL_D: &str = "0123456789mtA";
const PLSEL_P: &str = "0123456789mtABCcgDEFGHI";
const PLSEL_H: &str = "JKLMNOPQRSTUVWXYZw";
const PLSEL_A: &str = "0123456789mtABCcgDEFGHIJKLMNOPQRSTUVWXYZw";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[allow(clippy::upper_case_acronyms)]
pub enum TimeMode {
    ET,
    UT,
    UTC,
    LMT,
    LAT,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StepUnit {
    Days,
    Minutes,
    Seconds,
    Years,
    Months,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EphemerisChoice {
    Swiss,
    Moshier,
    Jpl,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpecialEvent {
    LunarEclipse,
    SolarEclipse,
    Occultation,
    RiseSet,
    MeridianTransit,
    Heliacal,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DiffMode {
    None,
    Diff,
    DiffAbs,
    DiffHelio,
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct SiderealArgs {
    pub mode: i32,
    pub user_t0: f64,
    pub user_ayan: f64,
    pub user_ut: bool,
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct HouseArgs {
    pub longitude: f64,
    pub latitude: f64,
    pub system: char,
    pub hpos_method: i32,
}

#[derive(Debug, Clone, Default)]
pub struct EclipseFilters {
    pub total: bool,
    pub annular: bool,
    pub annular_total: bool,
    pub partial: bool,
    pub penumbral: bool,
    pub central: bool,
    pub noncentral: bool,
    pub local: bool,
    pub how: bool,
    pub hocal: bool,
}

#[derive(Debug, Clone)]
pub struct SweTestArgs {
    // Time input
    pub begin_date: Option<String>,
    pub time_input: String,
    pub time_mode: TimeMode,

    // Body selection
    pub planet_selection: String,
    /// `-xs` text (C `sastno`, default "433" = Eros); read with `c_atoi`.
    pub asteroid_number: String,
    pub star_name: Option<String>,
    /// `-xv` text (C `spmoon`, default "9501" = Io); read with `c_atoi`.
    pub planet_moon: String,
    /// `-xz` text (C `shyp`, default "1" = Cupido); read with `c_atoi`.
    pub fictitious: String,

    /// `-astposDDD[,orb]`: list named asteroids within `astpos_orb` degrees of
    /// ecliptic longitude `DDD`. `None` unless the option is given.
    pub astpos: Option<f64>,
    pub astpos_orb: f64,

    // Stepping
    pub step_count: i32,
    pub has_n: bool,
    pub step_size: f64,
    pub step_unit: StepUnit,

    // Observer
    pub geo_longitude: f64,
    pub geo_latitude: f64,
    pub geo_elevation: f64,
    pub have_geopos: bool,
    pub heliocentric: bool,
    pub barycentric: bool,
    pub planetocentric: Option<i32>,

    // Frame/flags
    pub speed: bool,
    pub speed3: bool,
    pub no_speed: bool,
    pub no_aberration: bool,
    pub no_deflection: bool,
    pub no_nutation: bool,
    pub truepos: bool,
    pub j2000: bool,
    pub icrs: bool,
    pub jplhor: bool,
    pub jplhora: bool,
    pub center_of_body: bool,
    pub topocentric: bool,
    pub equatorial: bool,
    pub xyz: bool,
    pub force_iflag: Option<i32>,

    // Ephemeris source
    pub ephemeris: EphemerisChoice,
    pub ephe_dir: Option<String>,
    pub jpl_file: String,

    // Sidereal
    pub sidereal: bool,
    pub do_ayanamsa: bool,
    pub sid_mode: i32,
    pub sid_user_t0: f64,
    pub sid_user_ayan: f64,
    pub sid_user_ut: bool,

    // Houses
    pub do_houses: bool,
    pub house_system: char,
    pub hpos_method: i32,

    // Output format
    pub format: String,
    pub gap: String,
    pub have_gap_parameter: bool,
    pub with_header: bool,
    pub with_header_always: bool,
    pub horizontal: bool,
    pub dms: bool,
    pub round_sec: bool,
    pub round_min: bool,
    pub extra_precision: bool,
    pub short_output: bool,

    // Special events
    pub special_event: Option<SpecialEvent>,
    pub search_flag: i32,
    pub hel_using_av: bool,

    // Eclipse filters
    pub eclipse_filters: EclipseFilters,

    // Rise/set options
    pub no_refrac: bool,
    pub disc_center: bool,
    pub disc_bottom: bool,
    pub hindu: bool,

    // Heliacal
    pub atmosphere: [f64; 4],
    pub observer_params: [f64; 6],

    // Differential
    pub diff_mode: DiffMode,
    pub diff_planet: char,

    // Misc
    pub backward: bool,
    pub direction: i32,
    pub tidal_acc: Option<f64>,
    pub amod: Option<AmodArg>,
    pub show_file_limit: bool,
    pub chart_link: bool,
    pub use_fixstar2: bool,
    pub orbital_elements: bool,
    pub nutation_output: bool,
    pub hel_flag: i32,

    // testaa
    pub testaa: Option<String>,

    // with_glp (Astrodienst internal)
    pub with_glp: bool,
}

impl Default for SweTestArgs {
    fn default() -> Self {
        Self {
            begin_date: None,
            time_input: String::new(),
            time_mode: TimeMode::ET,

            planet_selection: PLSEL_D.to_owned(),
            asteroid_number: "433".to_owned(),
            star_name: None,
            planet_moon: "9501".to_owned(),
            fictitious: "1".to_owned(),
            astpos: None,
            astpos_orb: 0.5,

            step_count: 1,
            has_n: false,
            step_size: 1.0,
            step_unit: StepUnit::Days,

            geo_longitude: 0.0,
            geo_latitude: 51.5,
            geo_elevation: 0.0,
            have_geopos: false,
            heliocentric: false,
            barycentric: false,
            planetocentric: None,

            speed: false,
            speed3: false,
            no_speed: false,
            no_aberration: false,
            no_deflection: false,
            no_nutation: false,
            truepos: false,
            j2000: false,
            icrs: false,
            jplhor: false,
            jplhora: false,
            center_of_body: false,
            topocentric: false,
            equatorial: false,
            xyz: false,
            force_iflag: None,

            ephemeris: EphemerisChoice::Swiss,
            ephe_dir: None,
            jpl_file: swisseph::constants::FNAME_DFT.to_owned(),

            sidereal: false,
            do_ayanamsa: false,
            sid_mode: 0, // SE_SIDM_FAGAN_BRADLEY
            sid_user_t0: 0.0,
            sid_user_ayan: 0.0,
            sid_user_ut: false,

            do_houses: false,
            house_system: 'P',
            hpos_method: 0,

            format: "PLBRS".to_owned(),
            gap: " ".to_owned(),
            have_gap_parameter: false,
            with_header: true,
            with_header_always: false,
            horizontal: false,
            dms: false,
            round_sec: false,
            round_min: false,
            extra_precision: false,
            short_output: false,

            special_event: None,
            search_flag: 0,
            hel_using_av: false,

            eclipse_filters: EclipseFilters::default(),

            no_refrac: false,
            disc_center: false,
            disc_bottom: false,
            hindu: false,

            atmosphere: [1013.25, 15.0, 40.0, 0.0],
            observer_params: [0.0; 6],

            diff_mode: DiffMode::None,
            diff_planet: '0',

            backward: false,
            direction: 1,
            tidal_acc: None,
            amod: None,
            show_file_limit: false,
            chart_link: false,
            use_fixstar2: false,
            orbital_elements: false,
            nutation_output: false,
            hel_flag: 0,

            testaa: None,

            with_glp: false,
        }
    }
}

fn parse_comma_f64s(s: &str, out: &mut [f64]) {
    let s = s.strip_prefix('[').unwrap_or(s);
    for (i, part) in s.split(',').enumerate() {
        if i >= out.len() {
            break;
        }
        if let Ok(v) = part.trim().parse::<f64>() {
            out[i] = v;
        }
    }
}

/// Number of `-amod` model slots (C `NSE_MODELS`: D,P,P,N,B,J,J,S).
pub const NSE_MODELS: usize = 8;

/// The `-amod` argument as given: the raw text (echoed in C's end-of-output
/// hint, and whose `+` asks for the full model listing) and the C model codes
/// (`swed.astro_models[]` after `set_astro_models`: 0 = default, missing fields 0).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AmodArg {
    pub text: String,
    pub codes: [i32; NSE_MODELS],
}

impl AmodArg {
    /// The models these codes select (unknown codes keep the default).
    pub fn models(&self) -> AstroModels {
        models_from_codes(&self.codes)
    }
}

/// Parse the `-amod` model list (C `set_astro_models`: comma-separated model
/// numbers, D,P,P,N,B,J,J,S). An empty string or empty field means "default"
/// (C's `atoi("")` = 0). C's `swe_set_astro_models` also accepts SE-version
/// presets (`SE2.06`); those are not supported here (swisseph-rs/173 wontfix),
/// and any non-numeric field is rejected rather than silently becoming 0.
/// A trailing `+` (C: list all available models in the end-of-output report)
/// has no effect on the models themselves. Fields past the eighth are ignored,
/// as in C.
fn parse_astro_models(s: &str) -> Result<AmodArg, String> {
    let mut codes = [0_i32; NSE_MODELS];
    let fields = s.strip_suffix('+').unwrap_or(s).split(',');
    for (slot, p) in codes.iter_mut().zip(fields) {
        let p = p.trim();
        if !p.is_empty() {
            *slot = p.parse::<i32>().map_err(|_| {
                format!(
                    "-amod{s}: SE version presets are not supported; \
                     pass a numeric model list (e.g. -amod6,9,9,4,3,0,0,4)"
                )
            })?;
        }
    }
    Ok(AmodArg {
        text: s.to_string(),
        codes,
    })
}

fn models_from_codes(vals: &[i32; NSE_MODELS]) -> AstroModels {
    let mut m = AstroModels::default();
    if let Some(&v) = vals.first()
        && v > 0
    {
        m.delta_t = DeltaTModel::try_from(v).unwrap_or(m.delta_t);
    }
    if let Some(&v) = vals.get(1)
        && v > 0
        && let Some(p) = prec_model(v)
    {
        m.prec_longterm = p;
    }
    if let Some(&v) = vals.get(2)
        && v > 0
        && let Some(p) = prec_model(v)
    {
        m.prec_shortterm = p;
    }
    if let Some(&v) = vals.get(3)
        && v > 0
    {
        m.nutation = match v {
            1 => NutationModel::IAU1980,
            2 => NutationModel::IAUCorr1987,
            3 => NutationModel::IAU2000A,
            4 => NutationModel::IAU2000B,
            5 => NutationModel::Woolard,
            _ => m.nutation,
        };
    }
    if let Some(&v) = vals.get(4)
        && v > 0
    {
        m.bias = match v {
            1 => BiasModel::None,
            2 => BiasModel::IAU2000,
            3 => BiasModel::IAU2006,
            _ => m.bias,
        };
    }
    if let Some(&v) = vals.get(5)
        && v > 0
        && v == 1
    {
        m.jplhor_mode = JplHorMode::LongAgreement;
    }
    if let Some(&v) = vals.get(6)
        && v > 0
    {
        m.jplhora_mode = match v {
            1 => JplHoraMode::V1,
            2 => JplHoraMode::V2,
            3 => JplHoraMode::V3,
            _ => m.jplhora_mode,
        };
    }
    if let Some(&v) = vals.get(7)
        && v > 0
    {
        m.sidereal_time = match v {
            1 => SiderealTimeModel::IAU1976,
            2 => SiderealTimeModel::IAU2006,
            3 => SiderealTimeModel::IersConv2010,
            4 => SiderealTimeModel::Longterm,
            _ => m.sidereal_time,
        };
    }
    m
}

fn prec_model(v: i32) -> Option<PrecessionModel> {
    match v {
        1 => Some(PrecessionModel::IAU1976),
        2 => Some(PrecessionModel::Laskar1986),
        3 => Some(PrecessionModel::WillEpsLask),
        4 => Some(PrecessionModel::Williams1994),
        5 => Some(PrecessionModel::Simon1994),
        6 => Some(PrecessionModel::IAU2000),
        7 => Some(PrecessionModel::Bretagnon2003),
        8 => Some(PrecessionModel::IAU2006),
        9 => Some(PrecessionModel::Vondrak2011),
        10 => Some(PrecessionModel::Owen1990),
        11 => Some(PrecessionModel::Newcomb),
        _ => None,
    }
}

pub fn parse_args(args: &[String]) -> Result<SweTestArgs, String> {
    let mut a = SweTestArgs::default();
    let mut i = 1;
    while i < args.len() {
        let arg = &args[i];

        if let Some(rest) = arg.strip_prefix("-utc") {
            a.time_mode = TimeMode::UTC;
            if !rest.is_empty() {
                a.time_input = rest.to_owned();
            }
        } else if let Some(rest) = arg.strip_prefix("-ut") {
            a.time_mode = TimeMode::UT;
            if !rest.is_empty() {
                a.time_input = rest.to_owned();
            }
        } else if arg.starts_with("-glp") {
            a.with_glp = true;
        } else if arg.starts_with("-hor") {
            a.horizontal = true;
        } else if arg.starts_with("-head") {
            a.with_header = false;
        } else if arg.starts_with("+head") {
            a.with_header_always = true;
        } else if arg == "-j2000" {
            a.j2000 = true;
        } else if arg == "-icrs" {
            a.icrs = true;
        } else if arg == "-cob" {
            a.center_of_body = true;
        } else if let Some(rest) = arg.strip_prefix("-ay") {
            a.do_ayanamsa = true;
            a.sid_mode = rest.parse::<i32>().unwrap_or(0);
        } else if let Some(rest) = arg.strip_prefix("-sidt0") {
            a.sidereal = true;
            let mode = rest.parse::<i32>().unwrap_or(0);
            a.sid_mode = if mode == 0 { 0 } else { mode };
            a.sid_mode |= 256; // SE_SIDBIT_ECL_T0
        } else if let Some(rest) = arg.strip_prefix("-sidsp") {
            a.sidereal = true;
            let mode = rest.parse::<i32>().unwrap_or(0);
            a.sid_mode = if mode == 0 { 0 } else { mode };
            a.sid_mode |= 512; // SE_SIDBIT_SSY_PLANE
        } else if let Some(rest) = arg.strip_prefix("-sidudef") {
            a.sidereal = true;
            a.sid_mode = 255; // SE_SIDM_USER
            let rest = rest.strip_prefix('[').unwrap_or(rest);
            let parts: Vec<&str> = rest.splitn(3, ',').collect();
            if !parts.is_empty() {
                a.sid_user_t0 = parts[0].parse::<f64>().unwrap_or(0.0);
            }
            if parts.len() > 1 {
                a.sid_user_ayan = parts[1].parse::<f64>().unwrap_or(0.0);
            }
            if rest.contains("jdisut") {
                a.sid_user_ut = true;
            }
        } else if let Some(rest) = arg.strip_prefix("-sidbit") {
            a.sid_mode |= rest.parse::<i32>().unwrap_or(0);
        } else if let Some(rest) = arg.strip_prefix("-sid") {
            a.sidereal = true;
            a.sid_mode = rest.parse::<i32>().unwrap_or(0);
        } else if arg == "-jplhora" {
            a.jplhora = true;
        } else if arg == "-jplhor" {
            a.jplhor = true;
        } else if let Some(rest) = arg.strip_prefix("-j") {
            // -jNNNN → Julian day as begin_date (note: begin_date includes the 'j' prefix)
            a.begin_date = Some(format!("j{rest}"));
        } else if let Some(rest) = arg.strip_prefix("-ejpl") {
            a.ephemeris = EphemerisChoice::Jpl;
            if !rest.is_empty() {
                a.jpl_file = rest.to_owned();
            }
        } else if let Some(rest) = arg.strip_prefix("-edir") {
            if !rest.is_empty() {
                a.ephe_dir = Some(rest.to_owned());
            }
        } else if arg == "-eswe" {
            a.ephemeris = EphemerisChoice::Swiss;
        } else if arg == "-emos" {
            a.ephemeris = EphemerisChoice::Moshier;
        } else if let Some(rest) = arg.strip_prefix("-helflag") {
            a.hel_flag = rest.parse::<i32>().unwrap_or(0);
            if a.hel_flag >= 64 {
                // SE_HELFLAG_AV
                a.hel_using_av = true;
            }
        } else if arg == "-hel" {
            a.heliocentric = true;
        } else if arg == "-bary" {
            a.barycentric = true;
        } else if let Some(rest) = arg.strip_prefix("-house") {
            let rest = rest.strip_prefix('[').unwrap_or(rest);
            let parts: Vec<&str> = rest.split(',').collect();
            if !parts.is_empty() {
                a.geo_longitude = parts[0].parse::<f64>().unwrap_or(0.0);
            }
            if parts.len() > 1 {
                a.geo_latitude = parts[1].parse::<f64>().unwrap_or(0.0);
            }
            if parts.len() > 2
                && let Some(c) = parts[2].chars().next()
            {
                a.house_system = c;
            }
            a.do_houses = true;
            a.have_geopos = true;
        } else if let Some(rest) = arg.strip_prefix("-hsy") {
            if let Some(c) = rest.chars().next() {
                a.house_system = c;
            }
            if rest.len() > 1 {
                a.hpos_method = rest[1..].parse::<i32>().unwrap_or(0);
            }
            a.have_geopos = true;
        } else if let Some(rest) = arg.strip_prefix("-topo") {
            a.topocentric = true;
            let rest = rest.strip_prefix('[').unwrap_or(rest);
            let mut vals = [0.0_f64; 3];
            parse_comma_f64s(rest, &mut vals);
            a.geo_longitude = vals[0];
            a.geo_latitude = vals[1];
            a.geo_elevation = vals[2];
            a.have_geopos = true;
        } else if let Some(rest) = arg.strip_prefix("-geopos") {
            let rest = rest.strip_prefix('[').unwrap_or(rest);
            let mut vals = [0.0_f64; 3];
            parse_comma_f64s(rest, &mut vals);
            a.geo_longitude = vals[0];
            a.geo_latitude = vals[1];
            a.geo_elevation = vals[2];
            a.have_geopos = true;
        } else if arg == "-true" {
            a.truepos = true;
        } else if arg == "-noaberr" {
            a.no_aberration = true;
        } else if arg == "-nodefl" {
            a.no_deflection = true;
        } else if arg == "-nonut" {
            a.no_nutation = true;
        } else if arg == "-speed3" {
            a.speed3 = true;
        } else if arg == "-speed" {
            a.speed = true;
        } else if arg == "-nospeed" {
            a.no_speed = true;
        } else if let Some(rest) = arg.strip_prefix("-testaa") {
            a.ephemeris = EphemerisChoice::Jpl;
            a.jpl_file = "de200.eph".to_owned();
            match rest {
                "95" => a.begin_date = Some("j2449975.5".to_owned()),
                "96" => a.begin_date = Some("j2450442.5".to_owned()),
                "97" => a.begin_date = Some("j2450482.5".to_owned()),
                _ => {}
            }
            a.format = "PADRu".to_owned();
            a.time_mode = TimeMode::ET;
            a.planet_selection = "3".to_owned();
            a.testaa = Some(rest.to_owned());
        } else if let Some(rest) = arg.strip_prefix("-lmt") {
            a.time_mode = TimeMode::LMT;
            if !rest.is_empty() {
                a.time_input = rest.to_owned();
            }
        } else if arg == "-lat" {
            a.time_mode = TimeMode::LAT;
        } else if arg == "-lim" {
            a.show_file_limit = true;
        } else if arg == "-clink" {
            a.chart_link = true;
        } else if arg == "-lunecl" {
            a.special_event = Some(SpecialEvent::LunarEclipse);
        } else if arg == "-solecl" {
            a.special_event = Some(SpecialEvent::SolarEclipse);
            a.have_geopos = true;
        } else if arg == "-short" {
            a.short_output = true;
        } else if arg == "-occult" {
            a.special_event = Some(SpecialEvent::Occultation);
            a.have_geopos = true;
        } else if arg == "-ep" {
            a.extra_precision = true;
        } else if arg == "-hocal" {
            a.eclipse_filters.hocal = true;
        } else if arg == "-how" {
            a.eclipse_filters.how = true;
        } else if arg == "-total" {
            a.eclipse_filters.total = true;
        } else if arg == "-annular" {
            a.eclipse_filters.annular = true;
        } else if arg == "-anntot" {
            a.eclipse_filters.annular_total = true;
        } else if arg == "-partial" {
            a.eclipse_filters.partial = true;
        } else if arg == "-penumbral" {
            a.eclipse_filters.penumbral = true;
        } else if arg == "-noncentral" {
            a.eclipse_filters.central = false;
            a.eclipse_filters.noncentral = true;
        } else if arg == "-central" {
            a.eclipse_filters.noncentral = false;
            a.eclipse_filters.central = true;
        } else if arg == "-local" {
            a.eclipse_filters.local = true;
        } else if arg == "-rise" {
            a.special_event = Some(SpecialEvent::RiseSet);
            a.have_geopos = true;
        } else if arg == "-norefrac" {
            a.no_refrac = true;
        } else if arg == "-disccenter" {
            a.disc_center = true;
        } else if arg == "-hindu" {
            a.hindu = true;
            a.no_refrac = true;
            a.disc_center = true;
        } else if arg == "-discbottom" {
            a.disc_bottom = true;
        } else if arg == "-metr" {
            a.special_event = Some(SpecialEvent::MeridianTransit);
            a.have_geopos = true;
        } else if let Some(rest) = arg.strip_prefix("-amod") {
            a.amod = Some(parse_astro_models(rest)?);
        } else if let Some(rest) = arg.strip_prefix("-tidacc") {
            a.tidal_acc = rest.parse::<f64>().ok();
        } else if let Some(rest) = arg.strip_prefix("-hev") {
            a.special_event = Some(SpecialEvent::Heliacal);
            a.search_flag = 0;
            let rest = rest.strip_prefix('[').unwrap_or(rest);
            if !rest.is_empty() {
                // Extract numeric part (before any non-numeric suffix like "AV")
                let numeric: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
                if !numeric.is_empty() {
                    a.search_flag = numeric.parse::<i32>().unwrap_or(0);
                }
            }
            if arg.contains("AV") {
                a.hel_using_av = true;
            }
            a.have_geopos = true;
        } else if let Some(rest) = arg.strip_prefix("-at") {
            parse_comma_f64s(rest, &mut a.atmosphere);
        } else if let Some(rest) = arg.strip_prefix("-obs") {
            let rest = rest.strip_prefix('[').unwrap_or(rest);
            let mut vals = [0.0_f64; 2];
            parse_comma_f64s(rest, &mut vals);
            a.observer_params[0] = vals[0];
            a.observer_params[1] = vals[1];
        } else if let Some(rest) = arg.strip_prefix("-opt") {
            let rest = rest.strip_prefix('[').unwrap_or(rest);
            parse_comma_f64s(rest, &mut a.observer_params);
        } else if let Some(rest) = arg.strip_prefix("-astpos") {
            // -astposDDD[,orb]: DDD is an ecliptic longitude in [0,360), orb a
            // match radius in [0,1] degrees (default 0.5). Mirrors swetest.c's
            // sscanf(sp, "%lf,%lf", ...) + range gates exactly.
            let mut parts = rest.splitn(2, ',');
            if let Some(x1) = parts.next().and_then(|s| s.parse::<f64>().ok())
                && (0.0..360.0).contains(&x1)
            {
                a.astpos = Some(x1);
            }
            if let Some(x2) = parts.next().and_then(|s| s.parse::<f64>().ok())
                && (0.0..=1.0).contains(&x2)
            {
                a.astpos_orb = x2;
            }
        } else if arg == "-orbel" {
            a.orbital_elements = true;
        } else if arg == "-bwd" {
            a.backward = true;
            a.direction = -1;
        } else if let Some(rest) = arg.strip_prefix("-pc") {
            a.planetocentric = Some(c_atoi(rest));
        } else if let Some(rest) = arg.strip_prefix("-p") {
            match rest.chars().next() {
                Some('d') => a.planet_selection = PLSEL_D.to_owned(),
                Some('p') => a.planet_selection = PLSEL_P.to_owned(),
                Some('h') => a.planet_selection = PLSEL_H.to_owned(),
                Some('a') => a.planet_selection = PLSEL_A.to_owned(),
                _ => a.planet_selection = rest.to_owned(),
            }
        } else if let Some(rest) = arg.strip_prefix("-xs") {
            a.asteroid_number = rest.to_owned();
        } else if let Some(rest) = arg.strip_prefix("-xv") {
            a.planet_moon = rest.to_owned();
        } else if let Some(rest) = arg.strip_prefix("-xf") {
            a.star_name = Some(rest.to_owned());
        } else if let Some(rest) = arg.strip_prefix("-xz") {
            a.fictitious = rest.to_owned();
        } else if let Some(rest) = arg.strip_prefix("-x") {
            a.star_name = Some(rest.to_owned());
        } else if arg == "-nut" {
            a.nutation_output = true;
        } else if let Some(rest) = arg.strip_prefix("-n") {
            let n = rest.parse::<i32>().unwrap_or(0);
            a.step_count = if n == 0 { 20 } else { n };
            a.has_n = true;
        } else if let Some(rest) = arg.strip_prefix("-i") {
            let iflag_f = rest.parse::<i32>().unwrap_or(0);
            a.force_iflag = Some(iflag_f);
            if iflag_f & 0x200 != 0 {
                // SEFLG_XYZ
                a.format = "PX".to_owned();
            }
        } else if arg == "-swefixstar2" {
            a.use_fixstar2 = true;
        } else if let Some(rest) = arg.strip_prefix("-s") {
            // C: `tstep = atof(argv[i]+2)`, unit from the LAST char only — so
            // `-s2mo` is 2 months (atof stops at 'm'), not a parse of "2m".
            let last_char = rest.chars().last();
            a.step_size = c_atof(rest);
            match last_char {
                Some('m') => a.step_unit = StepUnit::Minutes,
                Some('s') => a.step_unit = StepUnit::Seconds,
                Some('y') => a.step_unit = StepUnit::Years,
                Some('o') => a.step_unit = StepUnit::Months,
                _ => a.step_unit = StepUnit::Days,
            }
        } else if let Some(rest) = arg.strip_prefix("-b") {
            a.begin_date = Some(rest.to_owned());
        } else if let Some(rest) = arg.strip_prefix("-f") {
            a.format = rest.to_owned();
        } else if let Some(rest) = arg.strip_prefix("-g") {
            a.have_gap_parameter = true;
            if rest.is_empty() {
                a.gap = "\t".to_owned();
            } else {
                a.gap = rest.to_owned();
            }
        } else if arg == "-dms" {
            a.dms = true;
        } else if arg.starts_with("-d") || arg.starts_with("-D") {
            let mode_char = arg.as_bytes()[1];
            let mut rest = &arg[2..];
            if rest.starts_with('h') {
                a.diff_mode = DiffMode::DiffHelio;
                rest = &rest[1..];
            } else if mode_char == b'd' {
                a.diff_mode = DiffMode::Diff;
            } else {
                a.diff_mode = DiffMode::DiffAbs;
            }
            // C: `if (ipldiff < 0) ipldiff = SE_SUN` — every letter without a
            // planet number (s, v, z, f, n, o, e, q, ..., unknown) means the Sun;
            // -xs/-xv/-xz are not consulted.
            a.diff_planet = rest
                .chars()
                .next()
                .filter(|&c| matches!(letter_to_body(c), BodySpec::Planet(_)))
                .unwrap_or('0');
        } else if arg == "-roundsec" {
            a.round_sec = true;
        } else if arg == "-roundmin" {
            a.round_min = true;
        } else if let Some(rest) = arg.strip_prefix("-t") {
            if !rest.is_empty() {
                a.time_input.push_str(rest);
            }
        } else if arg.starts_with("-h") || arg.starts_with("-?") {
            return Err("help".to_owned());
        } else {
            return Err(format!("illegal option {arg}"));
        }

        i += 1;
    }
    Ok(a)
}

#[derive(Debug, Clone)]
pub enum BodySpec {
    Planet(Body),
    Asteroid,
    FixedStar,
    PlanetMoon,
    Fictitious,
    EclipticNutation,
    Labels,
    DeltaT,
    TimeEquation,
    SiderealTime,
    Ayanamsha,
}

pub fn letter_to_body(letter: char) -> BodySpec {
    match letter {
        '0' => BodySpec::Planet(Body::Sun),
        '1' => BodySpec::Planet(Body::Moon),
        '2' => BodySpec::Planet(Body::Mercury),
        '3' => BodySpec::Planet(Body::Venus),
        '4' => BodySpec::Planet(Body::Mars),
        '5' => BodySpec::Planet(Body::Jupiter),
        '6' => BodySpec::Planet(Body::Saturn),
        '7' => BodySpec::Planet(Body::Uranus),
        '8' => BodySpec::Planet(Body::Neptune),
        '9' => BodySpec::Planet(Body::Pluto),
        'm' => BodySpec::Planet(Body::MeanNode),
        't' => BodySpec::Planet(Body::TrueNode),
        'A' => BodySpec::Planet(Body::MeanApogee),
        'B' => BodySpec::Planet(Body::OscuApogee),
        'C' => BodySpec::Planet(Body::Earth),
        'c' => BodySpec::Planet(Body::IntpApogee),
        'g' => BodySpec::Planet(Body::IntpPerigee),
        'D' => BodySpec::Planet(Body::Chiron),
        'E' => BodySpec::Planet(Body::Pholus),
        'F' => BodySpec::Planet(Body::Ceres),
        'G' => BodySpec::Planet(Body::Pallas),
        'H' => BodySpec::Planet(Body::Juno),
        'I' => BodySpec::Planet(Body::Vesta),
        c @ 'J'..='Z' => {
            let id = (c as i32) - ('J' as i32) + 40; // SE_CUPIDO=40
            BodySpec::Planet(Body::fictitious(id).unwrap())
        }
        'w' => BodySpec::Planet(Body::fictitious(58).unwrap()), // Waldemath
        's' => BodySpec::Asteroid,
        'v' => BodySpec::PlanetMoon,
        'z' => BodySpec::Fictitious,
        'f' => BodySpec::FixedStar,
        'n' | 'o' => BodySpec::EclipticNutation,
        'e' => BodySpec::Labels,
        'q' => BodySpec::DeltaT,
        'y' => BodySpec::TimeEquation,
        'x' => BodySpec::SiderealTime,
        'b' => BodySpec::Ayanamsha,
        'd' | 'p' | 'h' | 'a' => BodySpec::Labels, // preset selectors, should not appear as individual letters
        _ => BodySpec::Labels,
    }
}

impl SweTestArgs {
    pub fn build_iflag(&self) -> CalcFlags {
        let mut flags = CalcFlags::empty();

        match self.ephemeris {
            EphemerisChoice::Swiss => flags |= CalcFlags::SWIEPH,
            EphemerisChoice::Moshier => flags |= CalcFlags::MOSEPH,
            EphemerisChoice::Jpl => flags |= CalcFlags::JPLEPH,
        }

        if self.speed {
            flags |= CalcFlags::SPEED;
        }
        if self.speed3 {
            flags |= CalcFlags::SPEED3;
        }
        if self.truepos {
            flags |= CalcFlags::TRUEPOS;
        }
        if self.no_aberration {
            flags |= CalcFlags::NOABERR;
        }
        if self.no_deflection {
            flags |= CalcFlags::NOGDEFL;
        }
        if self.no_nutation {
            flags |= CalcFlags::NONUT;
        }
        if self.j2000 {
            flags |= CalcFlags::J2000;
        }
        if self.icrs {
            flags |= CalcFlags::ICRS;
        }
        if self.equatorial {
            flags |= CalcFlags::EQUATORIAL;
        }
        if self.xyz {
            flags |= CalcFlags::XYZ;
        }
        if self.topocentric {
            flags |= CalcFlags::TOPOCTR;
        }
        if self.heliocentric {
            flags |= CalcFlags::HELCTR;
        }
        if self.barycentric {
            flags |= CalcFlags::BARYCTR;
        }
        if self.sidereal {
            flags |= CalcFlags::SIDEREAL;
        }
        if self.jplhor {
            flags |= CalcFlags::DPSIDEPS_1980;
        }
        if self.jplhora {
            flags |= CalcFlags::JPLHOR_APPROX;
        }
        if self.center_of_body {
            flags |= CalcFlags::CENTER_BODY;
        }

        if let Some(iflag_f) = self.force_iflag {
            flags = CalcFlags::from_bits_truncate(iflag_f as u32);
        }

        // C's post-parse logic: if format contains S/s/Q and no SPEED3 and not no_speed, add SPEED
        if (self.format.contains('S') || self.format.contains('s') || self.format.contains('Q'))
            && !flags.contains(CalcFlags::SPEED3)
            && !self.no_speed
        {
            flags |= CalcFlags::SPEED;
        }

        flags
    }

    pub fn to_ephemeris_config(&self) -> EphemerisConfig {
        let mut config = EphemerisConfig {
            ephemeris_source: match self.ephemeris {
                EphemerisChoice::Swiss => EphemerisSource::Swiss,
                EphemerisChoice::Moshier => EphemerisSource::Moshier,
                EphemerisChoice::Jpl => EphemerisSource::Jpl,
            },
            ..EphemerisConfig::default()
        };

        if let Some(ref dir) = self.ephe_dir {
            config.ephe_path = Some(PathBuf::from(dir));
        } else if self.ephemeris != EphemerisChoice::Moshier {
            config.ephe_path = Some(PathBuf::from("."));
        }

        // Numbered asteroids and planetary moons are loaded eagerly (stateless
        // design), so their numbers must be declared before construction. An
        // absent file would abort construction, whereas C only fails the one
        // body's row — so declare only files that are present, and only when
        // the selection uses them (`s` -> `-xs`, `v` -> `-xv`, incl. C's defaults).
        // `-astpos` needs every named asteroid whose .se1 file is present.
        if let Some(ref dir) = config.ephe_path {
            let mut nums: Vec<i32> = Vec::new();
            let ast = c_atoi(&self.asteroid_number);
            if self.planet_selection.contains('s')
                && swisseph::sweph_file::asteroid_file_exists(dir, ast)
            {
                nums.push(ast);
            }
            let pm = c_atoi(&self.planet_moon);
            if self.planet_selection.contains('v')
                && (9000..=9999).contains(&pm)
                && swisseph::sweph_file::open_planet_moon_file(dir, pm).is_ok()
            {
                config.planet_moon_numbers.push(pm);
            }
            // -cob reads Jupiter..Pluto from their 9n99 center-of-body files
            // (selection chars '5'..'9' are ipl 5..9).
            if self.center_of_body {
                for ipl in 5_i32..=9 {
                    let cob = 9000 + ipl * 100 + 99;
                    let ch = char::from_digit(ipl.unsigned_abs(), 10)
                        .expect("invariant: ipl is a single decimal digit");
                    if self.planet_selection.contains(ch)
                        && !config.planet_moon_numbers.contains(&cob)
                        && swisseph::sweph_file::open_planet_moon_file(dir, cob).is_ok()
                    {
                        config.planet_moon_numbers.push(cob);
                    }
                }
            }
            if self.astpos.is_some()
                && let Some(dir_str) = dir.to_str()
                && let Ok(named) = crate::astpos::get_named_ast_list(dir_str)
            {
                nums.extend(
                    named
                        .into_iter()
                        .filter(|&n| swisseph::sweph_file::asteroid_file_exists(dir, n)),
                );
            }
            config.asteroid_numbers = nums;
        }

        if self.ephemeris == EphemerisChoice::Jpl {
            config.jpl_filename = Some(self.jpl_file.clone());
        }

        // C calls swe_set_topo unconditionally (swetest.c:1393), with the
        // Greenwich default when no -topo/-geopos was given: the azalt columns
        // calc with TOPOCTR even without -topo.
        config.topographic = Some(TopoPosition {
            longitude: self.geo_longitude,
            latitude: self.geo_latitude,
            altitude: self.geo_elevation,
        });

        if self.sidereal || self.do_ayanamsa {
            config.set_sidereal_mode(
                if self.sid_mode == 255 {
                    self.sid_mode
                        | if self.sid_user_ut {
                            1024 // SE_SIDBIT_USER_UT
                        } else {
                            0
                        }
                } else {
                    self.sid_mode
                },
                self.sid_user_t0,
                self.sid_user_ayan,
            );
        }

        if let Some(tid_acc) = self.tidal_acc {
            config.tidal_acceleration = Some(tid_acc);
        }

        if let Some(amod) = &self.amod {
            config.astro_models = amod.models();
        }

        config
    }

    pub fn body_specs(&self) -> Vec<BodySpec> {
        self.planet_selection.chars().map(letter_to_body).collect()
    }
}

/// C `atof`: parse the longest leading decimal-float prefix (after leading
/// whitespace), returning 0.0 when there is none.
fn c_atof(s: &str) -> f64 {
    let s = s.trim_start();
    let b = s.as_bytes();
    let digits_from = |mut i: usize| {
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        i
    };
    let mut end = usize::from(matches!(b.first(), Some(b'+' | b'-')));
    let int_end = digits_from(end);
    let mut has_digits = int_end > end;
    end = int_end;
    if b.get(end) == Some(&b'.') {
        let frac_end = digits_from(end + 1);
        has_digits |= frac_end > end + 1;
        end = frac_end;
    }
    if !has_digits {
        return 0.0;
    }
    if matches!(b.get(end), Some(b'e' | b'E')) {
        let exp_start = end + 1 + usize::from(matches!(b.get(end + 1), Some(b'+' | b'-')));
        let exp_end = digits_from(exp_start);
        if exp_end > exp_start {
            end = exp_end;
        }
    }
    s[..end].parse().unwrap_or(0.0)
}

/// C `atoi`: optional leading whitespace and sign, then the leading decimal
/// digits; anything after is ignored and no digits gives 0 (`"5abc"` -> 5,
/// `""` -> 0). swetest reads `-xs`/`-xv`/`-xz` this way.
pub(crate) fn c_atoi(s: &str) -> i32 {
    let t = s.trim_start();
    let (neg, digits) = match t.as_bytes().first() {
        Some(b'-') => (true, &t[1..]),
        Some(b'+') => (false, &t[1..]),
        _ => (false, t),
    };
    let n = digits
        .bytes()
        .take_while(u8::is_ascii_digit)
        .fold(0i32, |acc, d| {
            acc.saturating_mul(10).saturating_add(i32::from(d - b'0'))
        });
    if neg { -n } else { n }
}

#[cfg(test)]
mod tests {
    use super::parse_args;
    use swisseph::{AstroModels, DeltaTModel, NutationModel, PrecessionModel};

    #[test]
    fn step_size_uses_atof_prefix() {
        use super::{StepUnit, c_atof};
        let a = parse_args(&argv(&["-s2mo"])).unwrap();
        assert_eq!((a.step_size, a.step_unit), (2.0, StepUnit::Months));
        let a = parse_args(&argv(&["-s30m"])).unwrap();
        assert_eq!((a.step_size, a.step_unit), (30.0, StepUnit::Minutes));
        let a = parse_args(&argv(&["-s0.5"])).unwrap();
        assert_eq!((a.step_size, a.step_unit), (0.5, StepUnit::Days));
        assert_eq!(c_atof(" -1.5e2x"), -150.0);
        assert_eq!(c_atof("1e"), 1.0);
        assert_eq!(c_atof(".5"), 0.5);
        assert_eq!(c_atof("mo"), 0.0);
    }

    #[test]
    fn diff_letter_without_planet_number_means_sun() {
        // C: `if (ipldiff < 0) ipldiff = SE_SUN` (swetest.c:1258), so -ds ignores -xs.
        let diff = |args: &[&str]| parse_args(&argv(args)).unwrap().diff_planet;
        for letter in ["s", "v", "z", "f", "n", "o", "e", "x", "b", "a", "%", ""] {
            assert_eq!(diff(&[&format!("-d{letter}"), "-xs50"]), '0', "-d{letter}");
        }
        assert_eq!(diff(&["-dh4"]), '4');
        assert_eq!(diff(&["-DD"]), 'D');
        assert_eq!(diff(&["-dw"]), 'w');
    }

    #[test]
    fn body_numbers_use_c_defaults_and_atoi() {
        use super::{BodySpec, c_atoi};
        use crate::compute::resolve_body;
        use swisseph::types::Body;
        assert_eq!(c_atoi(" -12x"), -12);
        assert_eq!(c_atoi("5abc"), 5);
        assert_eq!(c_atoi(""), 0);
        let body =
            |args: &[&str], spec: BodySpec| resolve_body(&spec, &parse_args(&argv(args)).unwrap());
        // C defaults: shyp "1" (+39 = Cupido), sastno "433", spmoon "9501".
        assert_eq!(
            body(&["-pz"], BodySpec::Fictitious),
            Body::fictitious(40).ok()
        );
        assert_eq!(
            body(&["-pz", "-xz5abc"], BodySpec::Fictitious),
            Body::fictitious(44).ok()
        );
        assert_eq!(body(&["-ps"], BodySpec::Asteroid), Body::asteroid(433).ok());
        assert_eq!(
            body(&["-pv"], BodySpec::PlanetMoon),
            Body::planet_moon(501).ok()
        );
        // C passes atoi(spmoon) straight through: -xv5 is Jupiter.
        assert_eq!(
            body(&["-pv", "-xv5"], BodySpec::PlanetMoon),
            Some(Body::Jupiter)
        );
    }

    fn argv(rest: &[&str]) -> Vec<String> {
        std::iter::once("swetest")
            .chain(rest.iter().copied())
            .map(str::to_owned)
            .collect()
    }

    #[test]
    fn astpos_parses_longitude_and_orb() {
        let a = parse_args(&argv(&["-astpos346.194,0.1"])).unwrap();
        assert_eq!(a.astpos, Some(346.194));
        assert!((a.astpos_orb - 0.1).abs() < 1e-12);
    }

    #[test]
    fn cob_declares_9n99_files_for_selected_outer_planets() {
        let edir = format!("-edir{}/../ephe", env!("CARGO_MANIFEST_DIR"));
        let pm = |args: &[&str]| {
            let mut v = vec![edir.as_str()];
            v.extend_from_slice(args);
            parse_args(&argv(&v))
                .unwrap()
                .to_ephemeris_config()
                .planet_moon_numbers
        };
        assert_eq!(pm(&["-p0569", "-cob"]), vec![9599, 9699, 9999]);
        assert_eq!(pm(&["-p0569"]), Vec::<i32>::new());
        // -xv9599 already declares Jupiter's COB file; -cob must not repeat it.
        assert_eq!(pm(&["-p5v", "-xv9599", "-cob"]), vec![9599]);
    }

    #[test]
    fn astpos_orb_defaults_to_half_degree() {
        let a = parse_args(&argv(&["-astpos181"])).unwrap();
        assert_eq!(a.astpos, Some(181.0));
        assert_eq!(a.astpos_orb, 0.5);
    }

    #[test]
    fn astpos_rejects_out_of_range_values() {
        // longitude >= 360 is ignored (astpos stays None); orb > 1 falls back to default.
        let a = parse_args(&argv(&["-astpos400,5"])).unwrap();
        assert_eq!(a.astpos, None);
        assert_eq!(a.astpos_orb, 0.5);
    }

    #[test]
    fn amod_numeric_list_parses() {
        let a = parse_args(&argv(&["-amod5,9,9,4"])).unwrap();
        let m = a.amod.expect("-amod sets amod").models();
        assert_eq!(m.delta_t, DeltaTModel::StephensonEtc2016);
        assert_eq!(m.prec_longterm, PrecessionModel::Vondrak2011);
        assert_eq!(m.prec_shortterm, PrecessionModel::Vondrak2011);
        assert_eq!(m.nutation, NutationModel::IAU2000B);
    }

    #[test]
    fn amod_empty_string_and_empty_fields_mean_defaults() {
        // C: "" -> AMODELS_SE_2_1004 (all defaults); atoi("") = 0 per field.
        let a = parse_args(&argv(&["-amod"])).unwrap();
        assert_eq!(a.amod.map(|m| m.models()), Some(AstroModels::default()));
        let a = parse_args(&argv(&["-amod5,,"])).unwrap();
        let m = a.amod.expect("-amod sets amod").models();
        assert_eq!(m.delta_t, DeltaTModel::StephensonEtc2016);
        assert_eq!(m.prec_longterm, AstroModels::default().prec_longterm);
    }

    #[test]
    fn amod_rejects_se_version_presets() {
        let e = parse_args(&argv(&["-amodSE2.06"])).unwrap_err();
        assert!(e.contains("SE version presets are not supported"), "{e}");
        assert!(parse_args(&argv(&["-amod6,x,9"])).is_err());
    }

    #[test]
    fn amod_accepts_trailing_plus_like_c() {
        // C's own hint suggests "-amod5,9,9,4+" and "-amod5,0,0,0,0,0,0,0,+".
        let a = parse_args(&argv(&["-amod5,9,9,4+"])).unwrap();
        let b = parse_args(&argv(&["-amod5,9,9,4"])).unwrap();
        assert_eq!(a.amod.map(|m| m.codes), b.amod.map(|m| m.codes));
        let c = parse_args(&argv(&["-amod5,0,0,0,0,0,0,0,+"])).unwrap();
        assert_eq!(
            c.amod.map(|m| m.models().delta_t),
            Some(DeltaTModel::StephensonEtc2016)
        );
    }
}
