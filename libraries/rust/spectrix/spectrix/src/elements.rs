use crate::error::{Error, Result};

pub const SYMBOLS: [&str; 100] = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl",
    "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As",
    "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In",
    "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
    "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl",
    "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk",
    "Cf", "Es", "Fm",
];

pub fn atomic_number(symbol: &str) -> Option<u32> {
    SYMBOLS
        .iter()
        .position(|&s| s == symbol)
        .map(|i| i as u32 + 1)
}

pub fn parse_formula(formula: &str) -> Result<Vec<(u32, f64)>> {
    let chars: Vec<char> = formula.chars().collect();
    let mut out: Vec<(u32, f64)> = Vec::new();
    let mut i = 0;
    while i < chars.len() {
        if !chars[i].is_ascii_uppercase() {
            return Err(Error::input(format!(
                "formula '{formula}': unexpected '{}'",
                chars[i]
            )));
        }
        let mut j = i + 1;
        while j < chars.len() && chars[j].is_ascii_lowercase() {
            j += 1;
        }
        let symbol: String = chars[i..j].iter().collect();
        let z = atomic_number(&symbol).ok_or_else(|| {
            Error::input(format!("formula '{formula}': unknown element '{symbol}'"))
        })?;
        let mut k = j;
        while k < chars.len() && (chars[k].is_ascii_digit() || chars[k] == '.') {
            k += 1;
        }
        let count = if k == j {
            1.0
        } else {
            let text: String = chars[j..k].iter().collect();
            text.parse::<f64>()
                .map_err(|_| Error::input(format!("formula '{formula}': bad count '{text}'")))?
        };
        if !(count > 0.0) {
            return Err(Error::input(format!(
                "formula '{formula}': count must be positive"
            )));
        }
        match out.iter_mut().find(|e| e.0 == z) {
            Some(e) => e.1 += count,
            None => out.push((z, count)),
        }
        i = k;
    }
    if out.is_empty() {
        return Err(Error::input("empty chemical formula"));
    }
    out.sort_by_key(|e| e.0);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn symbols_are_in_order() {
        assert_eq!(atomic_number("H"), Some(1));
        assert_eq!(atomic_number("W"), Some(74));
        assert_eq!(atomic_number("Pb"), Some(82));
        assert_eq!(atomic_number("U"), Some(92));
        assert_eq!(atomic_number("Fm"), Some(100));
        assert_eq!(atomic_number("Xx"), None);
    }

    #[test]
    fn parses_formulas() {
        assert_eq!(parse_formula("H2O").unwrap(), vec![(1, 2.0), (8, 1.0)]);
        assert_eq!(
            parse_formula("C5H8O2").unwrap(),
            vec![(1, 8.0), (6, 5.0), (8, 2.0)]
        );
        assert_eq!(
            parse_formula("CH3COOH").unwrap(),
            vec![(1, 4.0), (6, 2.0), (8, 2.0)]
        );
        assert_eq!(
            parse_formula("Ca10.5P6").unwrap(),
            vec![(15, 6.0), (20, 10.5)]
        );
        assert!(parse_formula("h2o").is_err());
        assert!(parse_formula("Qq2").is_err());
        assert!(parse_formula("").is_err());
    }
}
