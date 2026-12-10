//! Thermo scan filter strings, e.g. `FTMS + p NSI d Full ms2 445.12@hcd30.00 [110.00-2000.00]`.
//!
//! The filter string is a compact text rendering of a scan event. Tokens
//! appear in a fixed order; flags that are switched off in the scan event are
//! left out (they mean "unspecified" in a filter), flags that are on print
//! their token.

use super::device::{Reaction, ScanEvent};

/// Field encodings of the scan event structure.
mod code {
    // fields with on/off/any encoded as 0/1/2
    pub const ON: u8 = 0;
    pub const OFF: u8 = 1;
    // fields with off/on/any encoded as 0/1/2
    pub const ON2: u8 = 1;
    // fields with on/any/off encoded as 0/1/2
    pub const ON3: u8 = 0;
    // voltage layouts
    pub const V_NONE: u8 = 0;
    pub const V_SINGLE: u8 = 1;
    pub const V_RAMP: u8 = 2;
    pub const V_SIM: u8 = 3;
}

/// Precursor activation tokens by activation type code.
const ACTIVATION_TOKENS: [&str; 39] = [
    "cid", "mpd", "ecd", "pqd", "etd", "hcd", "Any", "sa", "ptr", "netd", "nptr", "uvpd", "eid", "ee", "ir",
    "modeD", "modeE", "modeF", "modeG", "modeG", "modeI", "modeJ", "modeK", "modeL", "modeM", "modeN",
    "modeO", "modeP", "modeQ", "modeR", "modeS", "modeT", "modeU", "modeV", "modeW", "modeX", "modeY",
    "modeZ", "LastActivation",
];

const ANALYZER_TOKENS: [&str; 8] = ["ITMS", "TQMS", "SQMS", "TOFMS", "FTMS", "Sector", "", "ASTMS"];

const IONIZATION_TOKENS: [&str; 22] = [
    "EI", "CI", "FAB", "ESI", "APCI", "NSI", "TSP", "FD", "MALDI", "GD", "", "PSI", "cNSI", "IM1", "IM2", "IM3",
    "IM4", "IM5", "IM6", "IM7", "IM8", "IM9",
];

const LOWER_FLAGS: [(u32, &str); 14] = [
    (0x1, "e"),
    (0x2, "g"),
    (0x4, "h"),
    (0x8, "i"),
    (0x10, "j"),
    (0x20, "k"),
    (0x40, "l"),
    (0x80, "m"),
    (0x100, "n"),
    (0x200, "o"),
    (0x4800, "q"),
    (0x800, "s"),
    (0x1000, "x"),
    (0x2000, "y"),
];

const UPPER_FLAGS: [(u32, &str); 21] = [
    (0x1, "A"),
    (0x2, "B"),
    (0x4, "F"),
    (0x8, "G"),
    (0x10, "H"),
    (0x20, "I"),
    (0x40, "J"),
    (0x80, "K"),
    (0x100, "L"),
    (0x200, "M"),
    (0x400, "N"),
    (0x800, "O"),
    (0x1000, "Q"),
    (0x2000, "R"),
    (0x4000, "S"),
    (0x8000, "T"),
    (0x10000, "U"),
    (0x20000, "V"),
    (0x40000, "W"),
    (0x80000, "X"),
    (0x100000, "Y"),
];

/// Fixed point formatting with `p` decimals. Exact midpoints of the binary
/// value round to even, which is also what .NET does for "F" formats.
pub fn fixed(x: f64, p: usize) -> String {
    format!("{x:.p$}")
}

struct Builder {
    out: String,
    mass_precision: usize,
}

impl Builder {
    fn token(&mut self, t: &str) {
        self.out.push_str(t);
        self.out.push(' ');
    }

    fn mass(&self, x: f64) -> String {
        fixed(x, self.mass_precision)
    }

    fn energy(&self, x: f64) -> String {
        fixed(x, 2)
    }

    /// A flag stored as on/off/any where "off" is shown as unspecified.
    fn flag_on(&mut self, value: u8, on: u8, t: &str) {
        if value == on {
            self.token(t);
        }
    }

    /// A flag stored as on/off/any shown as given (on: token, off: !token).
    fn flag_tristate(&mut self, value: u8, t: &str) {
        match value {
            code::ON => self.token(t),
            code::OFF => self.token(&format!("!{t}")),
            _ => {}
        }
    }

    fn voltage(&mut self, values: &[f64], offset: usize, voltage_type: u8, t: &str) {
        let mut tok = t.to_string();
        if matches!(voltage_type, code::V_SINGLE | code::V_RAMP) && !values.is_empty() {
            let off = offset.min(values.len() - 1);
            tok.push('=');
            tok.push_str(&self.energy(values[off]));
            if voltage_type == code::V_RAMP {
                tok.push('-');
                tok.push_str(&self.energy(values.get(off + 1).copied().unwrap_or(0.0)));
            }
        }
        self.token(&tok);
    }

    fn reactions(&mut self, reactions: &[Reaction]) {
        let mut s = String::new();
        for r in reactions {
            let sep = if s.is_empty() { "" } else { " " };
            let w = r.collision_energy_valid_ex;
            let energy_valid = w & 1 != 0;
            let energy = if energy_valid { self.energy(r.collision_energy) } else { String::new() };
            if w == 1 {
                // plain collision energy without a named activation
                s.push_str(&format!("{sep}{}@cid{energy}", self.mass(r.precursor_mass)));
                continue;
            }
            let kind = r.activation_type() as usize;
            if kind == 6 {
                s.push_str(&format!("{sep}{}", self.mass(r.precursor_mass)));
            } else if r.multiple_activation() {
                s.push_str(&format!("@{}{energy}", ACTIVATION_TOKENS[kind]));
            } else {
                s.push_str(&format!("{sep}{}@{}{energy}", self.mass(r.precursor_mass), ACTIVATION_TOKENS[kind]));
            }
        }
        if !s.is_empty() {
            self.out.push_str(&s);
            if !s.ends_with(' ') {
                self.out.push(' ');
            }
        }
    }
}

fn voltage_count(voltage_type: u8, all: usize) -> usize {
    match voltage_type {
        code::V_SINGLE => 1,
        code::V_RAMP => 2,
        code::V_SIM => all,
        _ => 0,
    }
}

/// Render the filter string of a scan event. `mass_precision` is the number
/// of decimals for masses, from the run header.
pub fn filter_string(ev: &ScanEvent, mass_precision: usize) -> String {
    let i = &ev.info;
    let mut b = Builder {
        out: String::new(),
        mass_precision,
    };
    let values = &ev.source_fragmentations;

    // Source fragmentation and compensation voltage settings as seen by the
    // filter: switched off or without values means unspecified.
    let (mut sid, mut sid_type) = (i.source_fragmentation, i.source_fragmentation_type);
    let n_sid = if sid == code::OFF || values.is_empty() {
        sid = 2;
        sid_type = 4;
        0
    } else {
        voltage_count(sid_type, values.len())
    };
    let (mut cv, mut cv_type) = (i.compensation_voltage, i.compensation_voltage_type);
    let n_cv = if cv == code::OFF || values.is_empty() {
        cv = 2;
        cv_type = 4;
        0
    } else {
        voltage_count(cv_type, values.len())
    };
    if n_sid + n_cv > values.len() && n_sid > 0 {
        sid = code::ON;
        sid_type = code::V_NONE;
    }

    if let Some(t) = ANALYZER_TOKENS.get(i.mass_analyzer_type as usize) {
        if !t.is_empty() {
            b.token(t);
        }
    }
    if i.scan_type_index != -1 {
        b.token(&format!("{{{},{}}}", i.scan_type_index >> 16, i.scan_type_index & 0xFFFF));
    }
    match i.polarity {
        0 => b.token("-"),
        1 => b.token("+"),
        _ => {}
    }
    match i.scan_data_type {
        0 => b.token("c"),
        1 => b.token("p"),
        _ => {}
    }
    if let Some(t) = IONIZATION_TOKENS.get(i.ionization_mode as usize) {
        if !t.is_empty() {
            b.token(t);
        }
    }
    b.flag_tristate(i.corona, "corona");
    b.flag_tristate(i.photo_ionization, "pi");
    match sid {
        code::ON => b.voltage(values, 0, sid_type, "sid"),
        code::OFF => b.token("!sid"),
        _ => {}
    }
    let cv_offset = if sid == code::ON {
        match sid_type {
            code::V_SINGLE => 1,
            code::V_RAMP => 2,
            _ => 0,
        }
    } else {
        0
    };
    match cv {
        code::ON => b.voltage(values, cv_offset, cv_type, "cv"),
        code::OFF => b.token("!cv"),
        _ => {}
    }
    // detector: valid / any / invalid; invalid is unspecified in a filter
    if i.detector == 0 {
        b.token(&format!("det={}", b.energy(i.detector_value)));
    }
    b.flag_on(i.turbo_scan, code::ON, "t");
    b.flag_on(i.enhanced, code::ON, "E");
    b.flag_on(i.param_a, code::ON2, "a");
    b.flag_on(i.param_b, code::ON2, "b");
    b.flag_on(i.param_f, code::ON2, "f");
    b.flag_on(i.sps_multi_notch, code::ON2, "sps");
    b.flag_on(i.param_r, code::ON2, "r");
    b.flag_on(i.param_v, code::ON2, "v");
    // dependent: no / yes / any
    if i.dependent_data == 1 {
        b.token("d");
    }
    b.flag_on(i.wideband, code::ON2, "w");
    for (mask, t) in LOWER_FLAGS {
        if (i.lower_flags as u32) & mask != 0 {
            b.token(t);
        }
    }
    for (mask, t) in UPPER_FLAGS {
        if (i.upper_flags as u32) & mask != 0 {
            b.token(t);
        }
    }
    if i.infrared_type & 0xF == code::ON2 {
        b.token(&format!("ir={}", b.energy(i.infrared_value as f64)));
    }
    b.flag_on(i.supplemental_activation, code::ON2, "sa");
    b.flag_on(i.multi_state_activation, code::ON2, "msa");
    // accurate mass: internal / external / off / any
    match i.accurate_mass_type {
        0 => b.token("AMI"),
        1 => b.token("AME"),
        _ => {}
    }
    b.flag_on(i.ultra, code::ON, "u");
    let scan_type = match i.scan_type {
        0 => "Full",
        1 => "Z",
        2 => "SIM",
        3 => "SRM",
        4 => "CRM",
        6 => "Q1MS",
        7 => "Q3MS",
        _ => "",
    };
    if !scan_type.is_empty() {
        b.token(scan_type);
    }
    match i.sector_scan {
        0 => b.token("BSCAN"),
        1 => b.token("ESCAN"),
        _ => {}
    }
    b.flag_on(i.lock, code::ON, "lock");
    b.flag_on(i.multiplex, code::ON2, "msx");

    // MS order and precursors (not for Q1MS / Q3MS)
    if !matches!(i.scan_type, 6 | 7) {
        let order = i.ms_order;
        let with_reactions = match order {
            1 => {
                b.token("ms");
                false
            }
            -1 => {
                b.token("pr");
                true
            }
            -2 => {
                b.token("cnl");
                true
            }
            -3 => {
                b.token("cng");
                true
            }
            o if o >= 2 => {
                b.token(&format!("ms{o}"));
                true
            }
            _ => false,
        };
        if with_reactions {
            b.reactions(&ev.reactions);
        }
    }
    if i.multi_photon_dissociation_type == code::ON3 {
        b.token(&format!("mpd@{}", b.energy(i.multi_photon_dissociation)));
    }
    if i.electron_capture_dissociation_type == code::ON3 {
        b.token(&format!("ecd@{}", b.energy(i.electron_capture_dissociation)));
    }
    match i.free_region {
        0 => b.token("ffr1"),
        1 => b.token("ffr2"),
        _ => {}
    }

    if !ev.mass_ranges.is_empty() {
        let sim_energies =
            (sid == code::ON && sid_type == code::V_SIM) || (cv == code::ON && cv_type == code::V_SIM);
        let parts: Vec<String> = ev
            .mass_ranges
            .iter()
            .enumerate()
            .map(|(k, (lo, hi))| {
                let mut s = b.mass(*lo);
                if lo != hi {
                    s.push('-');
                    s.push_str(&b.mass(*hi));
                }
                if sim_energies {
                    if let Some(v) = values.get(k) {
                        s.push('@');
                        s.push_str(&b.energy(*v));
                    }
                }
                s
            })
            .collect();
        b.out.push('[');
        b.out.push_str(&parts.join(", "));
        b.out.push(']');
    }
    let n = b.out.trim_end_matches(' ').len();
    b.out.truncate(n);
    b.out
}

#[cfg(test)]
mod test {
    use super::fixed;

    #[test]
    fn test_fixed() {
        // values checked against .NET ToString("F<p>", InvariantCulture)
        assert_eq!(fixed(1669.15625, 4), "1669.1562");
        assert_eq!(fixed(1.0375, 3), "1.038");
        assert_eq!(fixed(0.125, 2), "0.12");
        assert_eq!(fixed(0.375, 2), "0.38");
        assert_eq!(fixed(2.5, 0), "2");
        assert_eq!(fixed(3.5, 0), "4");
        assert_eq!(fixed(1.005, 2), "1.00");
        assert_eq!(fixed(-0.001, 2), "-0.00");
        assert_eq!(fixed(9.999, 2), "10.00");
        assert_eq!(fixed(-45.0, 2), "-45.00");
        assert_eq!(fixed(350.0, 4), "350.0000");
    }
}
