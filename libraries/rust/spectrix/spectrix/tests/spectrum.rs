use spectrix::{
    Beam, BremSource, DataDir, Error, Kerma, Params, Physics, SpectrumOptions, Tables, Target,
};

fn data() -> Option<DataDir> {
    let dir = std::env::var("SPEKPY_DATA").ok()?;
    DataDir::new(dir).ok()
}

fn tube(kvp: f64, physics: Physics) -> Params {
    Params {
        kvp: Some(kvp),
        th: Some(12.0),
        physics: Some(physics),
        brem_source: Some(BremSource::Classical),
        tables: Tables::SpekPy,
        ..Params::default()
    }
}

#[test]
fn refuses_out_of_range_inputs() {
    let Some(d) = data() else { return };
    let bad = [
        Params {
            kvp: Some(501.0),
            tables: Tables::SpekPy,
            ..Params::default()
        },
        Params {
            kvp: Some(9.0),
            tables: Tables::SpekPy,
            ..Params::default()
        },
        Params {
            kvp: Some(60.0),
            targ: Target::Mo,
            tables: Tables::SpekPy,
            ..Params::default()
        },
        Params {
            trans: true,
            tables: Tables::SpekPy,
            ..Params::default()
        },
        Params {
            shift: Some(0.6),
            tables: Tables::SpekPy,
            ..Params::default()
        },
        Params {
            physics: Some(Physics::SpekpyV1),
            tables: Tables::SpekPy,
            ..Params::default()
        },
    ];
    for p in bad {
        assert!(matches!(
            Beam::new(d.clone(), p),
            Err(Error::Input(_) | Error::Unsupported(_))
        ));
    }
}

#[test]
fn same_input_gives_identical_bits() {
    let Some(d) = data() else { return };
    let run = || {
        let mut s = Beam::new(d.clone(), tube(90.0, Physics::Casim)).unwrap();
        s.filter("Al", 2.5).unwrap().filter("Cu", 0.1).unwrap();
        let (_, spk) = s.spectrum(&SpectrumOptions::default());
        let h = s.hvl1("Al", Kerma::Air).unwrap();
        (
            spk.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            h.to_bits(),
            s.kerma(false, Kerma::Air).to_bits(),
        )
    };
    assert_eq!(run(), run());
}

#[test]
fn bins_and_integrals_are_consistent() {
    let Some(d) = data() else { return };
    let mut s = Beam::new(d, tube(80.0, Physics::Casim)).unwrap();
    s.filter("Al", 2.5).unwrap();
    let k = s.k().to_vec();
    assert_eq!(k.len(), 158);
    assert_eq!(k[0], 1.25);
    assert_eq!(k[k.len() - 1], 79.75);
    let spk = s.spk();
    assert!(spk.iter().all(|v| v.is_finite() && *v >= 0.0));
    assert!(s.emean() > 30.0 && s.emean() < 80.0);
    let h1 = s.hvl1("Al", Kerma::Air).unwrap();
    let h2 = s.hvl2("Al", Kerma::Air).unwrap();
    assert!(h1 > 1.0 && h2 > h1);
    let thicker = {
        let mut t = Beam::new(data().unwrap(), tube(80.0, Physics::Casim)).unwrap();
        t.filter("Al", 5.0).unwrap();
        t.hvl1("Al", Kerma::Air).unwrap()
    };
    assert!(thicker > h1);
}

#[test]
fn repeated_filter_accumulates() {
    let Some(d) = data() else { return };
    let mut a = Beam::new(d.clone(), tube(70.0, Physics::Classical)).unwrap();
    a.filter("Al", 1.0)
        .unwrap()
        .filter("Cu", 0.1)
        .unwrap()
        .filter("Al", 1.5)
        .unwrap();
    assert_eq!(
        a.filters(),
        &[("Cu".to_string(), 0.1), ("Al".to_string(), 2.5)]
    );
    let mut b = Beam::new(d, tube(70.0, Physics::Classical)).unwrap();
    b.filter("Cu", 0.1).unwrap().filter("Al", 2.5).unwrap();
    assert_eq!(a.spk(), b.spk());
}

#[test]
fn reference_kerma_normalises() {
    let Some(d) = data() else { return };
    let mut s = Beam::new(d, tube(100.0, Physics::Casim)).unwrap();
    s.filter("Al", 3.0).unwrap();
    s.set_ref_kerma(Some(50.0));
    assert!((s.kerma(false, Kerma::Air) - 50.0).abs() < 1e-9);
}

#[test]
fn iec_preset_loads() {
    let Some(d) = data() else { return };
    let base = Params {
        physics: Some(Physics::Casim),
        tables: Tables::SpekPy,
        ..Params::default()
    };
    let (s, p) = Beam::from_preset(d, "PTB_IEC_RQA9", base)
        .map(|(mut s, p)| {
            s.clear_filters();
            (s, p)
        })
        .unwrap();
    assert_eq!(p.kvp, 120.0);
    assert_eq!(p.th, 20.0);
    assert_eq!(s.kvp(), 120.0);
    assert!(p
        .reference
        .iter()
        .any(|(k, v)| k == "hvl_1_al" && *v == 11.37));
}

fn digest(values: &[f64]) -> u64 {
    values.iter().fold(0xcbf2_9ce4_8422_2325u64, |h, v| {
        v.to_bits()
            .to_le_bytes()
            .iter()
            .fold(h, |h, b| (h ^ *b as u64).wrapping_mul(0x0100_0000_01b3))
    })
}

#[test]
fn golden_bits_across_platforms() {
    let Some(d) = data() else { return };
    let mut s = Beam::new(d, tube(100.0, Physics::Casim)).unwrap();
    s.filter("Al", 2.5).unwrap();
    let mut v = s.spk();
    v.push(s.hvl1("Al", Kerma::Air).unwrap());
    v.push(s.kerma(false, Kerma::Air));
    assert_eq!(format!("{:016x}", digest(&v)), "176a629406b9585f");
}

fn open_data() -> Option<std::sync::Arc<spectrix::OpenData>> {
    let raw = std::path::PathBuf::from(std::env::var("SPECTRIX_OPEN_DATA").ok()?);
    spectrix::OpenData::new(
        raw.join("epics2025/EPDL2025.ALL"),
        raw.join("epics2025/EADL2025.ALL"),
        raw.join("bremslib/BremsLib_v2.0.zip"),
        spectrix::Air::UsStandard1976,
    )
    .ok()
}

#[test]
fn bremslib_needs_open_data() {
    let Some(d) = data() else { return };
    let p = Params {
        brem_source: Some(BremSource::BremsLib),
        tables: Tables::SpekPy,
        ..Params::default()
    };
    assert!(matches!(Beam::new(d, p), Err(Error::Input(_))));
}

#[test]
fn open_data_is_the_default() {
    let Some(d) = data() else { return };
    assert_eq!(Params::default().tables, Tables::Open);
    assert!(matches!(
        Beam::new(d, Params::default()),
        Err(Error::Input(_))
    ));
}

#[test]
fn open_data_beam_is_deterministic_and_physical() {
    let (Some(d), Some(o)) = (data(), open_data()) else {
        return;
    };
    let run = || {
        let p = Params {
            kvp: Some(120.0),
            th: Some(20.0),
            open: Some(o.clone()),
            ..Params::default()
        };
        let mut b = Beam::new(d.clone(), p).unwrap();
        b.filter("Al", 2.5).unwrap();
        let spk = b.spk();
        assert!(spk.iter().all(|v| v.is_finite() && *v >= 0.0));
        let h1 = b.hvl1("Al", Kerma::Air).unwrap();
        let h2 = b.hvl2("Al", Kerma::Air).unwrap();
        assert!(h1 > 0.0 && h2 > h1);
        (
            spk.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            h1.to_bits(),
        )
    };
    assert_eq!(run(), run());
}

#[test]
fn open_data_tables_are_consistent() {
    let Some(o) = open_data() else { return };
    let w = o.element(74).unwrap();
    assert!(w.atomic_mass > 183.0 && w.atomic_mass < 185.0);
    let k = o.shell_lines(74, 1).unwrap().unwrap();
    assert!((k.edge_kev - 69.529).abs() < 1e-9);
    assert!((k.probability.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    let water = o.water().unwrap();
    let mu = o.mu_composition(&water, &[60.0]).unwrap()[0];
    let muen = o.muen_composition(&water, &[60.0]).unwrap()[0];
    assert!(muen > 0.0 && muen < mu);
    let s = o.scattering_function(8).unwrap();
    let (calc, epdl) = o.element(8).unwrap().incoherent_check(60.0, &s);
    assert!((calc / epdl - 1.0).abs() < 0.01);
    let b = o.brem(74).unwrap();
    assert!(b.dsigma_dk(74, 100.0, 50.0) > 0.0);
    assert_eq!(b.dsigma_dk(74, 100.0, 120.0), 0.0);
}

#[test]
fn us_standard_air_composition() {
    let Some(o) = open_data() else { return };
    let air = o.air.clone().unwrap();
    assert_eq!(air.density, 1.2250e-3);
    let total: f64 = air.elements.iter().map(|e| e.1).sum();
    assert!((total - 1.0).abs() < 1e-12);
    let n = air.elements.iter().find(|e| e.0 == 7).unwrap().1;
    let ar = air.elements.iter().find(|e| e.0 == 18).unwrap().1;
    assert!(n > 0.75 && n < 0.76);
    assert!(ar > 0.012 && ar < 0.013);
}

fn temp_file(name: &str) -> std::path::PathBuf {
    std::env::temp_dir().join(format!("spectrix-test-{}-{name}", std::process::id()))
}

#[test]
fn export_then_import_reproduces_the_spectrum() {
    let Some(d) = data() else { return };
    let mut a = Beam::new(d.clone(), tube(80.0, Physics::Casim)).unwrap();
    a.filter("Al", 2.5).unwrap();
    let file = temp_file("export.spk");
    a.export_spectrum(&file, ";", Some("round trip")).unwrap();
    let text = std::fs::read_to_string(&file).unwrap();
    assert!(text.starts_with("# Header Begin"));
    let base = Params {
        tables: Tables::SpekPy,
        ..Params::default()
    };
    let mut b = Beam::from_spectrum_file(d, &file, Some(';'), 100.0, 1.0, base).unwrap();
    std::fs::remove_file(&file).ok();
    assert_eq!(a.k(), b.k());
    for (x, y) in a.spk().iter().zip(b.spk()) {
        assert!((x - y).abs() <= 1e-8 * x.abs().max(1e-300));
    }
    let (h1, h2) = (
        a.hvl1("Al", Kerma::Air).unwrap(),
        b.hvl1("Al", Kerma::Air).unwrap(),
    );
    assert!((h2 / h1 - 1.0).abs() < 1e-6);
}

#[test]
fn import_two_columns_and_refuse_bad_files() {
    let Some(d) = data() else { return };
    let file = temp_file("two.txt");
    std::fs::write(&file, "# energy fluence\n0.5 1\n1.5 10\n2.5 20\n3.5 15\n").unwrap();
    let base = Params {
        tables: Tables::SpekPy,
        ..Params::default()
    };
    let b = Beam::from_spectrum_file(d.clone(), &file, None, 100.0, 1.0, base.clone()).unwrap();
    assert_eq!(b.k(), &[1.5, 2.5, 3.5]);
    assert_eq!(b.kvp(), 4.0);
    std::fs::write(&file, "1 2 3\n4 5\n").unwrap();
    assert!(matches!(
        Beam::from_spectrum_file(d, &file, None, 100.0, 1.0, base),
        Err(Error::Format(_))
    ));
    std::fs::remove_file(&file).ok();
}

#[test]
fn saved_state_reloads_bit_identically() {
    let Some(d) = data() else { return };
    let mut a = Beam::new(d.clone(), tube(110.0, Physics::Casim)).unwrap();
    a.add_material(
        "Alloy",
        spectrix::Material {
            density: 2.8,
            elements: vec![(13, 0.95), (12, 0.05)],
        },
    );
    a.filter("Alloy", 1.5).unwrap().filter("Cu", 0.1).unwrap();
    a.set_ref_kerma(Some(25.0));
    let file = temp_file("state.state");
    a.save_state(&file, Some("test")).unwrap();
    let b = Beam::load_state(d, &file, None).unwrap();
    std::fs::remove_file(&file).ok();
    assert_eq!(a.filters(), b.filters());
    assert_eq!(a.spk(), b.spk());
    assert_eq!(a.kerma(false, Kerma::Air), b.kerma(false, Kerma::Air));
}

#[test]
fn formula_materials() {
    let w =
        spectrix::Material::from_formula("H2O", 1.0, |z| Ok(if z == 1 { 1.008 } else { 15.999 }))
            .unwrap();
    assert_eq!(w.elements.len(), 2);
    assert!((w.elements[0].1 - 2.0 * 1.008 / (2.0 * 1.008 + 15.999)).abs() < 1e-15);
    assert!(spectrix::Material::from_formula("H2O", 0.0, |_| Ok(1.0)).is_err());
    let Some(o) = open_data() else { return };
    let pmma = o.material_from_formula("C5H8O2", 1.19).unwrap();
    assert_eq!(
        pmma.elements.iter().map(|e| e.0).collect::<Vec<_>>(),
        vec![1, 6, 8]
    );
    assert!((pmma.elements.iter().map(|e| e.1).sum::<f64>() - 1.0).abs() < 1e-12);
    let water = o.material_from_formula("H2O", 1.0).unwrap();
    assert_eq!(water.elements, o.water().unwrap().elements);
}

#[test]
fn iapws_vapour_pressure_check_values() {
    let p = spectrix::saturation_vapour_pressure_pa(273.16).unwrap();
    assert!((p - 611.657).abs() < 5e-4, "{p}");
    let p = spectrix::saturation_vapour_pressure_pa(373.1243).unwrap();
    assert!((p - 101325.0).abs() < 1.0, "{p}");
    assert!(spectrix::saturation_vapour_pressure_pa(250.0).is_err());
}

#[test]
fn humid_air_density_and_composition() {
    let Some(o) = open_data() else { return };
    let ptb = o
        .air_at(&spectrix::AirConditions {
            temperature_c: 20.0,
            pressure_kpa: 101.3,
            relative_humidity: 0.65,
        })
        .unwrap();
    assert!(
        (ptb.density / 1.1974e-3 - 1.0).abs() < 1e-3,
        "{}",
        ptb.density
    );
    let total: f64 = ptb.elements.iter().map(|e| e.1).sum();
    assert!((total - 1.0).abs() < 1e-12);
    let dry = o
        .air_at(&spectrix::AirConditions {
            temperature_c: 15.0,
            pressure_kpa: 101.325,
            relative_humidity: 0.0,
        })
        .unwrap();
    assert!((dry.density / 1.2250e-3 - 1.0).abs() < 1e-12);
}

fn open_with_electrons() -> Option<std::sync::Arc<spectrix::OpenData>> {
    let raw = std::path::PathBuf::from(std::env::var("SPECTRIX_OPEN_DATA").ok()?);
    spectrix::OpenData::with_electrons(
        raw.join("epics2025/EPDL2025.ALL"),
        raw.join("epics2025/EADL2025.ALL"),
        raw.join("epics2025/EEDL2025.ALL"),
        raw.join("bremslib/BremsLib_v2.0.zip"),
        spectrix::Air::UsStandard1976,
    )
    .ok()
}

#[test]
fn electron_stopping_power_and_radiative_yield() {
    let Some(o) = open_with_electrons() else {
        return;
    };
    let water = o.water().unwrap();
    let t = [1e5, 1e6];
    let (h, ox) = (
        o.stopping_power(1, &t).unwrap(),
        o.stopping_power(8, &t).unwrap(),
    );
    let col: Vec<f64> = (0..2)
        .map(|i| water.elements[0].1 * h.collision[i] + water.elements[1].1 * ox.collision[i])
        .collect();
    assert!(col[0] > 4.0e6 && col[0] < 4.25e6, "{}", col[0]);
    assert!(col[1] > 1.78e6 && col[1] < 1.9e6, "{}", col[1]);
    let y = o.radiative_yield(&water).unwrap();
    assert!(y.at(1e4) < y.at(1e5) && y.at(1e5) < y.at(1e6));
    assert!(y.at(1e6) > 3.4e-3 && y.at(1e6) < 3.9e-3, "{}", y.at(1e6));
    let air = o.air.clone().unwrap();
    let k = [30.0, 100.0];
    let a = o.muen_composition(&air, &k).unwrap();
    let b = o.muen_composition_radiative(&air, &k).unwrap();
    for i in 0..2 {
        let g = 1.0 - b[i] / a[i];
        assert!(g > 0.0 && g < 1e-3, "{g}");
    }
}

fn extended_beam(
    d: &DataDir,
    o: &std::sync::Arc<spectrix::OpenData>,
    refine: spectrix::Refinements,
) -> Beam {
    let p = Params {
        kvp: Some(80.0),
        th: Some(12.0),
        open: Some(o.clone()),
        refine,
        ..Params::default()
    };
    let mut b = Beam::new(d.clone(), p).unwrap();
    b.filter("Al", 2.5).unwrap();
    b
}

#[test]
fn refinements_default_to_the_spekpy_model() {
    let r = spectrix::Refinements::default();
    assert!(r.is_spekpy());
    assert_eq!(r.angular, spectrix::Angular::SpekPy);
    assert_eq!(r.anode_roughness_um, 0.0);
    assert!(!r.radiative_loss);
    let Some(d) = data() else { return };
    let p = Params {
        refine: spectrix::Refinements::extended(),
        ..tube(80.0, Physics::Casim)
    };
    assert!(matches!(Beam::new(d, p), Err(Error::Input(_))));
}

#[test]
fn partial_wave_emission_is_physical_and_deterministic() {
    let (Some(d), Some(o)) = (data(), open_data()) else {
        return;
    };
    let pw = spectrix::Refinements {
        angular: spectrix::Angular::PartialWave,
        ..Default::default()
    };
    let a = extended_beam(&d, &o, pw).spk();
    let b = extended_beam(&d, &o, pw).spk();
    assert_eq!(
        a.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
        b.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
    );
    let base = extended_beam(&d, &o, Default::default()).spk();
    let (sa, sb): (f64, f64) = (a.iter().sum(), base.iter().sum());
    assert!(a.iter().all(|v| v.is_finite() && *v >= 0.0));
    assert!((sa / sb - 1.0).abs() < 0.2, "{}", sa / sb);
    assert!(a != base);
    let t = o.angular(74).unwrap();
    let forward = t.eval(10.0, 0.5, 100.0);
    let backward = t.eval(170.0, 0.5, 100.0);
    assert!(forward > 0.0 && backward > 0.0);
}

#[test]
fn anode_roughness_hardens_the_beam() {
    let (Some(d), Some(o)) = (data(), open_data()) else {
        return;
    };
    let rough = spectrix::Refinements {
        anode_roughness_um: 5.0,
        ..Default::default()
    };
    let mut flat = extended_beam(&d, &o, Default::default());
    let mut aged = extended_beam(&d, &o, rough);
    assert!(aged.kerma(false, Kerma::Air) < flat.kerma(false, Kerma::Air));
    assert!(aged.hvl1("Al", Kerma::Air).unwrap() > flat.hvl1("Al", Kerma::Air).unwrap());
    let bad = spectrix::Refinements {
        anode_roughness_um: -1.0,
        ..Default::default()
    };
    let p = Params {
        kvp: Some(80.0),
        open: Some(o.clone()),
        refine: bad,
        ..Params::default()
    };
    assert!(matches!(Beam::new(d, p), Err(Error::Input(_))));
}

#[test]
fn roughness_fit_recovers_a_known_layer() {
    let (Some(d), Some(o)) = (data(), open_data()) else {
        return;
    };
    let make = |kvp: f64, al: f64| {
        let params = Params {
            kvp: Some(kvp),
            th: Some(12.0),
            open: Some(o.clone()),
            ..Params::default()
        };
        spectrix::HvlMeasurement {
            params,
            filters: vec![("Al".into(), al)],
            materials: vec![],
            hvl_material: "Al".into(),
            hvl_mm: 1.0,
        }
    };
    let mut m = vec![make(60.0, 2.5), make(90.0, 3.0), make(120.0, 4.0)];
    for x in m.iter_mut() {
        x.hvl_mm = x.model(&d, 3.0).unwrap();
    }
    let fit = spectrix::fit_anode_roughness(&d, &m, 20.0).unwrap();
    assert!(
        (fit.anode_roughness_um - 3.0).abs() < 0.01,
        "{}",
        fit.anode_roughness_um
    );
    assert!(fit.rms < 1e-4);
}

#[test]
fn radiative_loss_needs_electron_data() {
    let (Some(d), Some(o)) = (data(), open_data()) else {
        return;
    };
    let p = Params {
        kvp: Some(80.0),
        open: Some(o),
        refine: spectrix::Refinements::extended(),
        ..Params::default()
    };
    assert!(matches!(Beam::new(d.clone(), p), Err(Error::Input(_))));
    let Some(oe) = open_with_electrons() else {
        return;
    };
    let with = extended_beam(&d, &oe, spectrix::Refinements::extended());
    let without = extended_beam(
        &d,
        &oe,
        spectrix::Refinements {
            angular: spectrix::Angular::PartialWave,
            ..Default::default()
        },
    );
    let r = with.kerma(false, Kerma::Air) / without.kerma(false, Kerma::Air);
    assert!(r < 1.0 && r > 0.999, "{r}");
}

#[test]
fn uncertainty_propagation() {
    let (Some(d), Some(o)) = (data(), open_data()) else {
        return;
    };
    let b = extended_beam(&d, &o, Default::default());
    let none = b.uncertainty(&spectrix::Tolerances::default()).unwrap();
    assert_eq!(none.hvl_1_al.standard_uncertainty, 0.0);
    assert!(none.hvl_1_al.contributions.is_empty());
    let tol = spectrix::Tolerances {
        kvp_kv: 1.0,
        anode_angle_deg: 1.0,
        filter_relative: 0.02,
        anode_roughness_um: 0.05,
    };
    let u = b.uncertainty(&tol).unwrap();
    assert_eq!(u.hvl_1_al.value, none.hvl_1_al.value);
    assert_eq!(u.hvl_1_al.contributions.len(), 4);
    let sum: f64 = u
        .hvl_1_al
        .contributions
        .iter()
        .map(|c| c.1 * c.1)
        .sum::<f64>()
        .sqrt();
    assert_eq!(sum, u.hvl_1_al.standard_uncertainty);
    let kv = u.hvl_1_al.contributions[0].1;
    assert!(kv > 0.0);
    assert!(u.kerma.contributions[0].1 > 0.0);
    assert!(u.hvl_1_al.standard_uncertainty / u.hvl_1_al.value < 0.1);
    let bad = spectrix::Tolerances {
        kvp_kv: -1.0,
        ..Default::default()
    };
    assert!(b.uncertainty(&bad).is_err());
}

#[test]
fn refinements_survive_save_and_load() {
    let (Some(d), Some(o)) = (data(), open_data()) else {
        return;
    };
    let r = spectrix::Refinements {
        angular: spectrix::Angular::PartialWave,
        anode_roughness_um: 2.0,
        radiative_loss: false,
    };
    let b = extended_beam(&d, &o, r);
    let path = temp_file("refined.state");
    b.save_state(&path, None).unwrap();
    let c = Beam::load_state(d, &path, Some(o)).unwrap();
    assert_eq!(
        b.spk().iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
        c.spk().iter().map(|v| v.to_bits()).collect::<Vec<_>>()
    );
    std::fs::remove_file(path).ok();
}

#[test]
fn changing_roughness_matches_a_fresh_build() {
    let (Some(d), Some(o)) = (data(), open_data()) else {
        return;
    };
    let rough = spectrix::Refinements {
        anode_roughness_um: 2.5,
        ..Default::default()
    };
    let fresh = extended_beam(&d, &o, rough).spk();
    let mut b = extended_beam(&d, &o, Default::default());
    b.set_anode_roughness(2.5).unwrap();
    assert_eq!(
        fresh.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
        b.spk().iter().map(|v| v.to_bits()).collect::<Vec<_>>()
    );
    let flat = extended_beam(&d, &o, Default::default()).spk();
    b.set_anode_roughness(0.0).unwrap();
    assert_eq!(
        flat.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
        b.spk().iter().map(|v| v.to_bits()).collect::<Vec<_>>()
    );
}
