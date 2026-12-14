use spectrix::{Beam, BremSource, DataDir, Kerma, OpenData, Params, Physics, Tables};
use std::fmt::Write;
use std::path::Path;
use std::sync::Arc;

const QUANTITIES: [(&str, &str); 5] = [
    ("hvl_1_al", "HVL1 Al"),
    ("hvl_2_al", "HVL2 Al"),
    ("hvl_1_cu", "HVL1 Cu"),
    ("hvl_2_cu", "HVL2 Cu"),
    ("e_mean", "Mean energy"),
];

struct Config {
    name: &'static str,
    brem: BremSource,
    open: Option<Arc<OpenData>>,
    air_layer: bool,
}

const AIR: &str = "Air (U.S. Standard Atmosphere 1976)";

fn evaluate(
    data: &DataDir,
    cfg: &Config,
    preset: &str,
) -> spectrix::Result<Vec<(String, f64, f64)>> {
    let p = data.preset(preset)?;
    let params = Params {
        kvp: Some(p.kvp),
        th: Some(p.th),
        dk: p.dk,
        physics: Some(Physics::Casim),
        brem_source: Some(cfg.brem),
        tables: if cfg.open.is_some() {
            Tables::Open
        } else {
            Tables::SpekPy
        },
        open: cfg.open.clone(),
        ..Params::default()
    };
    let mut b = Beam::new(data.clone(), params)?;
    let air = cfg.open.as_ref().and_then(|o| o.air.clone());
    for (name, t) in &p.filters {
        if !name.starts_with("Air") {
            b.filter(name, *t)?;
        } else if let (true, Some(a)) = (cfg.air_layer, &air) {
            b.add_material(AIR, a.clone());
            b.filter(AIR, *t)?;
        }
    }
    let mut out = Vec::new();
    for (key, _) in QUANTITIES {
        let Some(reference) = p.reference.iter().find(|(k, _)| k == key).map(|(_, v)| *v) else {
            continue;
        };
        let value = match key {
            "hvl_1_al" => b.hvl1("Al", Kerma::Air)?,
            "hvl_2_al" => b.hvl2("Al", Kerma::Air)?,
            "hvl_1_cu" => b.hvl1("Cu", Kerma::Air)?,
            "hvl_2_cu" => b.hvl2("Cu", Kerma::Air)?,
            _ => b.emean(),
        };
        out.push((key.to_string(), reference, value));
    }
    Ok(out)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 4 {
        eprintln!("usage: ptb_presets <spekpy data dir> <open data dir> <out.md>");
        std::process::exit(2);
    }
    let data = DataDir::new(&args[1]).expect("data dir");
    let raw = Path::new(&args[2]);
    let load = |air| {
        OpenData::new(
            raw.join("epics2025/EPDL2025.ALL"),
            raw.join("epics2025/EADL2025.ALL"),
            raw.join("bremslib/BremsLib_v2.0.zip"),
            air,
        )
        .expect("open data")
    };
    let open_air = load(spectrix::Air::UsStandard1976);
    let open_plain = load(spectrix::Air::SpekPyTable);
    let configs = [
        Config {
            name: "Open: BremsLib + EPICS2025, 1 m U.S. Standard air, air kerma from EPICS2025",
            brem: BremSource::BremsLib,
            open: Some(open_air),
            air_layer: true,
        },
        Config {
            name: "Open: BremsLib + EPICS2025, no air layer, air kerma from PENELOPE table",
            brem: BremSource::BremsLib,
            open: Some(open_plain.clone()),
            air_layer: false,
        },
        Config {
            name: "Kramers + SpekPy PENELOPE tables, no air layer",
            brem: BremSource::Classical,
            open: None,
            air_layer: false,
        },
    ];
    let presets: Vec<String> = (2..=10)
        .flat_map(|n| ["RQR", "RQA"].map(|q| format!("PTB_IEC_{q}{n}")))
        .collect();
    let mut md = String::new();
    writeln!(md, "# Spectrix vs PTB catalogue (IEC RQR/RQA)\n").unwrap();
    writeln!(md, "Reference values: Ankerhold, PTB-Dos-34 (2000), as stored in SpekPy's `state_def` presets. Model: `casim` shape, kVp, anode angle and filters from each preset. The first configuration includes the presets' 1000 mm air layer, using the U.S. Standard Atmosphere 1976 dry-air composition (Table 3) and sea-level density (Table 10, 1.2250 kg/m³), and computes air kerma from EPICS2025. The other two leave the air layer out and use SpekPy's PENELOPE `pene_muen_air` table for air kerma. Differences are (Spectrix − PTB) / PTB.\n").unwrap();
    let mut summary = String::new();
    writeln!(
        summary,
        "## Summary: mean |difference| and worst difference\n"
    )
    .unwrap();
    writeln!(
        summary,
        "| Configuration | HVL1 Al | HVL2 Al | HVL1 Cu | HVL2 Cu | Mean energy |"
    )
    .unwrap();
    writeln!(summary, "|---|---|---|---|---|---|").unwrap();
    let mut detail = String::new();
    for cfg in &configs {
        let mut stats: Vec<Vec<f64>> = vec![Vec::new(); QUANTITIES.len()];
        writeln!(detail, "\n## {}\n", cfg.name).unwrap();
        writeln!(
            detail,
            "| Quality | kVp | {} |",
            QUANTITIES
                .map(|q| format!("{} (PTB / Spectrix / diff)", q.1))
                .join(" | ")
        )
        .unwrap();
        writeln!(detail, "|---|---|{}", "---|".repeat(QUANTITIES.len())).unwrap();
        for preset in &presets {
            let kvp = data.preset(preset).map(|p| p.kvp).unwrap_or(f64::NAN);
            match evaluate(&data, cfg, preset) {
                Ok(rows) => {
                    let cells: Vec<String> = QUANTITIES
                        .iter()
                        .enumerate()
                        .map(|(qi, (key, _))| match rows.iter().find(|r| &r.0 == key) {
                            Some((_, r, v)) => {
                                let d = (v - r) / r;
                                stats[qi].push(d);
                                format!("{r:.4} / {v:.4} / {:+.1}%", 100.0 * d)
                            }
                            None => "-".into(),
                        })
                        .collect();
                    writeln!(
                        detail,
                        "| {} | {kvp} | {} |",
                        preset.trim_start_matches("PTB_IEC_"),
                        cells.join(" | ")
                    )
                    .unwrap();
                }
                Err(e) => writeln!(detail, "| {preset} | {kvp} | error: {e} |").unwrap(),
            }
        }
        let cells: Vec<String> = stats
            .iter()
            .map(|v| {
                if v.is_empty() {
                    return "-".into();
                }
                let mean = v.iter().map(|d| d.abs()).sum::<f64>() / v.len() as f64;
                let worst = v
                    .iter()
                    .copied()
                    .fold(0.0f64, |a, d| if d.abs() > a.abs() { d } else { a });
                format!("{:.1}% (worst {:+.1}%)", 100.0 * mean, 100.0 * worst)
            })
            .collect();
        writeln!(summary, "| {} | {} |", cfg.name, cells.join(" | ")).unwrap();
        eprintln!("{} done", cfg.name);
    }
    std::fs::write(&args[3], md + &summary + &detail).unwrap();
}
