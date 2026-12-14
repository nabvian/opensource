use serde_json::{json, Value};
use spectrix::{
    Beam, BremSource, DataDir, Geometry, Kerma, Params, Physics, SpectrumOptions, Tables, Target,
};
use std::time::Instant;

fn run(data: &DataDir, c: &Value) -> spectrix::Result<Value> {
    let start = Instant::now();
    let g = &c["geometry"];
    let mut geometry = Geometry::default();
    if g.is_object() {
        geometry = Geometry {
            x: g["x"].as_f64().unwrap(),
            y: g["y"].as_f64().unwrap(),
            z: g["z"].as_f64().unwrap(),
            mas: g["mas"].as_f64().unwrap(),
            brem: g["brem"].as_bool().unwrap(),
            char: g["char"].as_bool().unwrap(),
            obli: g["obli"].as_bool().unwrap(),
        };
    }
    let params = Params {
        kvp: c["kvp"].as_f64(),
        th: c["th"].as_f64(),
        dk: c["dk"].as_f64().unwrap_or(0.5),
        physics: Some(Physics::parse(c["physics"].as_str().unwrap())?),
        targ: Target::parse(c["targ"].as_str().unwrap())?,
        trans: c["trans"].as_bool().unwrap_or(false),
        thick: c["thick"].as_f64(),
        brem_source: Some(BremSource::Classical),
        tables: Tables::SpekPy,
        geometry,
        ..Params::default()
    };
    let mut s = Beam::new(data.clone(), params)?;
    for f in c["filters"].as_array().unwrap() {
        s.filter(f[0].as_str().unwrap(), f[1].as_f64().unwrap())?;
    }
    let (k, spk) = s.spectrum(&SpectrumOptions::default());
    let mut out = json!({
        "id": c["id"], "k": k, "spk": spk,
        "flu": s.flu(), "kerma": s.kerma(false, Kerma::Air), "emean": s.emean(),
    });
    if c["hvl"].as_bool().unwrap_or(false) {
        out["hvl1_al"] = json!(s.hvl1("Al", Kerma::Air)?);
        out["hvl2_al"] = json!(s.hvl2("Al", Kerma::Air)?);
        out["hvl1_cu"] = json!(s.hvl1("Cu", Kerma::Air)?);
    }
    out["seconds"] = json!(start.elapsed().as_secs_f64());
    Ok(out)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 4 {
        eprintln!("usage: run_cases <spekpy data dir> <cases.json> <out.json>");
        std::process::exit(2);
    }
    let data = DataDir::new(&args[1]).expect("data dir");
    let cases: Vec<Value> =
        serde_json::from_str(&std::fs::read_to_string(&args[2]).unwrap()).unwrap();
    let mut results = Vec::new();
    for c in &cases {
        match run(&data, c) {
            Ok(r) => {
                eprintln!(
                    "{} {:.3}s",
                    c["id"].as_str().unwrap(),
                    r["seconds"].as_f64().unwrap()
                );
                results.push(r);
            }
            Err(e) => {
                eprintln!("{} ERROR {e}", c["id"].as_str().unwrap());
                results.push(json!({"id": c["id"], "error": e.to_string()}));
            }
        }
    }
    std::fs::write(
        &args[3],
        serde_json::to_string(&json!({ "results": results })).unwrap(),
    )
    .unwrap();
}
