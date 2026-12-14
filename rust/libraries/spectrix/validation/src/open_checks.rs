use spectrix::*;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let raw = std::path::Path::new(&a[1]);
    let d = DataDir::new(&a[2]).unwrap();
    let o = OpenData::new(
        raw.join("epics2025/EPDL2025.ALL"),
        raw.join("epics2025/EADL2025.ALL"),
        raw.join("bremslib/BremsLib_v2.0.zip"),
        spectrix::Air::UsStandard1976,
    )
    .unwrap();
    println!("== incoherent integral / EPDL MT504");
    for z in [1u32, 8, 13, 29, 74] {
        let el = o.element(z).unwrap();
        let s = o.scattering_function(z).unwrap();
        let r: Vec<String> = [10.0, 30.0, 60.0, 100.0, 150.0]
            .iter()
            .map(|&k| {
                let (c, e) = el.incoherent_check(k, &s);
                format!("{:.5}", c / e)
            })
            .collect();
        println!("Z={z:3} {}", r.join(" "));
    }
    println!("== mu/rho EPDL2025 vs SpekPy pene_mu (max |rel| over 1..150 keV, 0.5 keV grid, skipping 0.3 keV around edges)");
    let pene = d.mu(MuSource::Pene).unwrap();
    for z in [4u32, 6, 7, 8, 13, 18, 29, 42, 74] {
        let el = o.element(z).unwrap();
        let edges: Vec<f64> = el.subshells.iter().map(|s| s.binding_ev / 1e3).collect();
        let k: Vec<f64> = (0..300)
            .map(|i| 1.25 + 0.5 * i as f64)
            .filter(|k| edges.iter().all(|e| (k - e).abs() > 0.3))
            .collect();
        let p = pene.mu_over_rho(z, &k).unwrap();
        let (mut worst, mut at) = (0.0f64, 0.0);
        let mut sum = 0.0;
        for (i, &kk) in k.iter().enumerate() {
            let r = el.mu_over_rho(kk, true) / p[i] - 1.0;
            sum += r.abs();
            if r.abs() > worst.abs() {
                worst = r;
                at = kk;
            }
        }
        let k20: Vec<f64> = [20.0, 50.0, 100.0].to_vec();
        let p20 = pene.mu_over_rho(z, &k20).unwrap();
        println!("Z={z:3} max {:+.4} at {at} keV, mean |rel| {:.4}; at 20/50/100 keV: {:+.4} {:+.4} {:+.4}", worst, sum / k.len() as f64,
            el.mu_over_rho(20.0, true)/p20[0]-1.0, el.mu_over_rho(50.0, true)/p20[1]-1.0, el.mu_over_rho(100.0, true)/p20[2]-1.0);
    }
    println!("== muen/rho water: computed from EPICS2025 vs SpekPy pene_muen_water");
    let w = o.water().unwrap();
    println!("water mass fractions {:?}", w.elements);
    let txt = std::fs::read_to_string(d.root().join("tables/pene_muen_water.dat")).unwrap();
    let v: serde_json::Value = serde_json::from_str(&txt).unwrap();
    let e = v["photon energy"].as_array().unwrap();
    let m = v["muen_over_rho_water"].as_array().unwrap();
    for (ei, mi) in e.iter().zip(m) {
        let k = ei.as_f64().unwrap() * 1e3;
        if k > 1000.0 {
            break;
        }
        let c = o.muen_composition(&w, &[k]).unwrap()[0];
        println!(
            "{k:9.3} keV  pene {:10.4e}  epics {:10.4e}  rel {:+.4}",
            mi.as_f64().unwrap(),
            c,
            c / mi.as_f64().unwrap() - 1.0
        );
    }
    println!(
        "== U.S. Standard Atmosphere 1976 dry air (Table 3 volume fractions, Table 10 density)"
    );
    let air = o.air.clone().unwrap();
    println!(
        "density {} g/cm3, mass fractions {:?}",
        air.density,
        air.elements
            .iter()
            .map(|(z, w)| format!("Z{z}:{w:.6}"))
            .collect::<Vec<_>>()
    );
    println!("== muen/rho air: computed from EPICS2025 vs SpekPy pene_muen_air");
    let txt = std::fs::read_to_string(d.root().join("tables/pene_muen_air.dat")).unwrap();
    let v: serde_json::Value = serde_json::from_str(&txt).unwrap();
    let e = v["photon energy"].as_array().unwrap();
    let m = v["muen_over_rho_air"].as_array().unwrap();
    for (ei, mi) in e.iter().zip(m) {
        let k = ei.as_f64().unwrap() * 1e3;
        if k > 1000.0 {
            break;
        }
        let c = o.muen_composition(&air, &[k]).unwrap()[0];
        println!(
            "{k:9.3} keV  pene {:10.4e}  epics {:10.4e}  rel {:+.4}",
            mi.as_f64().unwrap(),
            c,
            c / mi.as_f64().unwrap() - 1.0
        );
    }
    println!("== W lines EADL2025");
    for (d_, name) in [(1u32, "K"), (2, "L1"), (3, "L2"), (4, "L3")] {
        let l = o.shell_lines(74, d_).unwrap().unwrap();
        println!(
            "{name} edge {:.3} keV lines {:?}",
            l.edge_kev,
            l.energy_kev
                .iter()
                .zip(&l.probability)
                .map(|(e, p)| format!("{e:.3}:{p:.4}"))
                .collect::<Vec<_>>()
        );
    }
}
