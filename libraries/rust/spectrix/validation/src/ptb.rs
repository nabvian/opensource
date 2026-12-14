use spectrix::{
    fit_anode_roughness, Air, AirConditions, Angular, Beam, BremSource, DataDir, HvlMeasurement,
    Kerma, Material, OpenData, Params, Physics, Refinements, Tables,
};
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

const AIR: &str = "Air (open data)";
const KAPTON: &str = "Kapton Polyimide Film";
const KAPTON_OPEN: &str = "Polyimide (C22H10N2O5)";
const KAPTON_FORMULA: &str = "C22H10N2O5";
const KAPTON_DENSITY: f64 = 1.42;
const KAPTON_MM: f64 = 0.25;
const RQA10_AL_MM: f64 = 50.0;
const ROUGHNESS_LIMIT_UM: f64 = 20.0;

#[derive(Clone)]
struct Config {
    name: &'static str,
    brem: BremSource,
    open: Option<Arc<OpenData>>,
    refine: Refinements,
    ptb_setup: bool,
}

struct Setup {
    params: Params,
    filters: Vec<(String, f64)>,
    materials: Vec<(String, Material)>,
}

fn setup(data: &DataDir, cfg: &Config, preset: &str) -> spectrix::Result<Setup> {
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
        refine: cfg.refine,
        ..Params::default()
    };
    let mut filters = p.filters.clone();
    if cfg.ptb_setup {
        if preset.ends_with("RQA10") {
            for f in filters.iter_mut().filter(|f| f.0 == "Al") {
                f.1 = RQA10_AL_MM;
            }
        }
        let name = if cfg.open.is_some() {
            KAPTON_OPEN
        } else {
            KAPTON
        };
        filters.push((name.to_string(), KAPTON_MM));
    }
    let mut materials = Vec::new();
    if let (true, Some(o)) = (cfg.ptb_setup, &cfg.open) {
        materials.push((
            KAPTON_OPEN.to_string(),
            o.material_from_formula(KAPTON_FORMULA, KAPTON_DENSITY)?,
        ));
    }
    if let Some(air) = cfg.open.as_ref().and_then(|o| o.air.clone()) {
        for f in filters.iter_mut().filter(|f| f.0.starts_with("Air")) {
            f.0 = AIR.to_string();
        }
        materials.push((AIR.to_string(), air));
    }
    Ok(Setup {
        params,
        filters,
        materials,
    })
}

fn beam(data: &DataDir, s: &Setup) -> spectrix::Result<Beam> {
    let mut b = Beam::new(data.clone(), s.params.clone())?;
    for (name, m) in &s.materials {
        b.add_material(name, m.clone());
    }
    for (name, t) in &s.filters {
        b.filter(name, *t)?;
    }
    Ok(b)
}

fn evaluate(
    data: &DataDir,
    cfg: &Config,
    preset: &str,
) -> spectrix::Result<Vec<(String, f64, f64)>> {
    let p = data.preset(preset)?;
    let mut b = beam(data, &setup(data, cfg, preset)?)?;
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

fn measurements(
    data: &DataDir,
    cfg: &Config,
    presets: &[String],
) -> spectrix::Result<Vec<HvlMeasurement>> {
    let mut out = Vec::new();
    for preset in presets {
        let p = data.preset(preset)?;
        let s = setup(data, cfg, preset)?;
        for (key, matl) in [("hvl_1_al", "Al"), ("hvl_1_cu", "Cu")] {
            if let Some((_, v)) = p.reference.iter().find(|(k, _)| k == key) {
                out.push(HvlMeasurement {
                    params: s.params.clone(),
                    filters: s.filters.clone(),
                    materials: s.materials.clone(),
                    hvl_material: matl.to_string(),
                    hvl_mm: *v,
                });
            }
        }
    }
    Ok(out)
}

fn summarise(v: &[f64]) -> String {
    if v.is_empty() {
        return "-".into();
    }
    let mean = v.iter().map(|d| d.abs()).sum::<f64>() / v.len() as f64;
    let worst = v
        .iter()
        .copied()
        .fold(0.0f64, |a, d| if d.abs() > a.abs() { d } else { a });
    format!("{:.2}% (worst {:+.1}%)", 100.0 * mean, 100.0 * worst)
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
        OpenData::with_electrons(
            raw.join("epics2025/EPDL2025.ALL"),
            raw.join("epics2025/EADL2025.ALL"),
            raw.join("epics2025/EEDL2025.ALL"),
            raw.join("bremslib/BremsLib_v2.0.zip"),
            air,
        )
        .expect("open data")
    };
    let open_std = load(Air::UsStandard1976);
    let open_ptb = load(Air::Conditions(AirConditions {
        temperature_c: 20.0,
        pressure_kpa: 101.3,
        relative_humidity: 0.65,
    }));
    let partial_wave = Refinements {
        angular: Angular::PartialWave,
        ..Refinements::default()
    };
    let extended = Refinements::extended();
    let spekpy = |name, ptb_setup| Config {
        name,
        brem: BremSource::Nist,
        open: None,
        refine: Refinements::default(),
        ptb_setup,
    };
    let open = |name, o: &Arc<OpenData>, refine, ptb_setup| Config {
        name,
        brem: BremSource::BremsLib,
        open: Some(o.clone()),
        refine,
        ptb_setup,
    };
    let configs = [
        spekpy(
            "A. SpekPy 2.5.4 model and tables, presets as shipped",
            false,
        ),
        open(
            "B. Spectrix open data, presets as shipped",
            &open_std,
            Refinements::default(),
            false,
        ),
        spekpy("C. SpekPy 2.5.4 model and tables, PTB setup", true),
        open(
            "D. Spectrix open data, PTB setup",
            &open_ptb,
            Refinements::default(),
            true,
        ),
        open(
            "E. D + partial-wave angular emission",
            &open_ptb,
            partial_wave,
            true,
        ),
        open(
            "F. E + radiative loss in μen (extended model)",
            &open_ptb,
            extended,
            true,
        ),
    ];
    let presets: Vec<String> = (2..=10)
        .flat_map(|n| ["RQR", "RQA"].map(|q| format!("PTB_IEC_{q}{n}")))
        .collect();
    let mut md = String::new();
    writeln!(md, "# Spectrix vs PTB catalogue (IEC RQR/RQA)\n").unwrap();
    writeln!(
        md,
        "Reference values: Ankerhold, PTB-Dos-34 (2000), Table 4.34, as stored in SpekPy's `state_def` presets. All configurations use the `casim` electron model with each preset's kVp and 20° anode angle. Differences are (model − PTB) / PTB.\n\n\
\"Presets as shipped\" uses SpekPy's preset filters unchanged: Be window, Al, and 1000 mm of dry air. Configuration B uses U.S. Standard Atmosphere 1976 air instead of SpekPy's air table.\n\n\
\"PTB setup\" follows PTB-Dos-34 Section 2 and Table 2.4: it adds the 250 µm Kapton monitor chamber (SpekPy's `Kapton Polyimide Film` material for SpekPy; C₂₂H₁₀N₂O₅ at 1.42 g/cm³ for open data), uses 50.0 mm Al for RQA10 (the preset has 42.5 mm), and, for open data, air at PTB's reference conditions (20 °C, 101.3 kPa, 65 % relative humidity). SpekPy cannot model humid air, so configuration C keeps its dry-air table.\n"
    )
    .unwrap();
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
                .map(|q| format!("{} (PTB / model / diff)", q.1))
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
        let cells: Vec<String> = stats.iter().map(|v| summarise(v)).collect();
        writeln!(summary, "| {} | {} |", cfg.name, cells.join(" | ")).unwrap();
        eprintln!("{} done", cfg.name);
    }

    let fit_cfg = &configs[5];
    let all = measurements(&data, fit_cfg, &presets).expect("measurements");
    let global = fit_anode_roughness(&data, &all, ROUGHNESS_LIMIT_UM).expect("fit");
    let mut loo = Vec::new();
    let mut loo_rows = String::new();
    for (i, preset) in presets.iter().enumerate() {
        let train: Vec<String> = presets
            .iter()
            .enumerate()
            .filter(|(j, _)| *j != i)
            .map(|(_, p)| p.clone())
            .collect();
        let fit = fit_anode_roughness(
            &data,
            &measurements(&data, fit_cfg, &train).expect("measurements"),
            ROUGHNESS_LIMIT_UM,
        )
        .expect("fit");
        for m in measurements(&data, fit_cfg, std::slice::from_ref(preset)).expect("held out") {
            let flat = m.model(&data, 0.0).expect("model") / m.hvl_mm - 1.0;
            let fitted = m.model(&data, fit.anode_roughness_um).expect("model") / m.hvl_mm - 1.0;
            loo.push((flat, fitted));
            writeln!(
                loo_rows,
                "| {} | HVL1 {} | {:.2} | {:+.2}% | {:+.2}% |",
                preset.trim_start_matches("PTB_IEC_"),
                m.hvl_material,
                fit.anode_roughness_um,
                100.0 * flat,
                100.0 * fitted
            )
            .unwrap();
        }
        eprintln!("leave-one-out {preset} done");
    }
    let flat: Vec<f64> = loo.iter().map(|v| v.0).collect();
    let fitted: Vec<f64> = loo.iter().map(|v| v.1).collect();
    let mut rough = String::new();
    writeln!(rough, "\n## Anode roughness calibration\n").unwrap();
    writeln!(
        rough,
        "Model F, with one equivalent tungsten surface layer fitted to all 36 HVL1 values (Al and Cu): {:.3} µm (search range 0 to {ROUGHNESS_LIMIT_UM} µm), RMS residual {:.2}%.\n",
        global.anode_roughness_um,
        100.0 * global.rms
    )
    .unwrap();
    writeln!(
        rough,
        "Leave-one-out test: for each quality, the layer is fitted to the other 17 qualities and the held-out HVL1 values are predicted. Mean |difference| without the layer {}, with the fitted layer {}.\n",
        summarise(&flat),
        summarise(&fitted)
    )
    .unwrap();
    writeln!(
        rough,
        "| Quality | Quantity | Fitted layer (µm) | Without layer | With layer |\n|---|---|---|---|---|\n{loo_rows}"
    )
    .unwrap();
    std::fs::write(&args[3], md + &summary + &rough + &detail).unwrap();
}
