use std::{env, fs, path::PathBuf, process};

use impulse::orbital_mechanics::{
    assets::{load_bodies, load_nodes, load_routes, node_map},
    route_precompute::{PrecomputeConfig, build_route_leg_from_def},
};

#[derive(Debug, Default)]
struct Args {
    bodies: Option<PathBuf>,
    nodes: Option<PathBuf>,
    routes: Option<PathBuf>,
    output: PathBuf,
    departure_samples: usize,
    tof_samples: usize,
    tof_lower_factor: f64,
    tof_upper_factor: f64,
    high_dv_factor: f64,
    normal_score_alpha: f64,
    short_only: bool,
    per_route: bool,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("error: {e}");
        process::exit(1);
    }
}

fn run() -> Result<(), String> {
    let args = parse_args(env::args().skip(1))?;

    let bodies_path = args
        .bodies
        .ok_or_else(|| "--bodies <path> is required".to_string())?;
    let nodes_path = args
        .nodes
        .ok_or_else(|| "--nodes <path> is required".to_string())?;
    let routes_path = args
        .routes
        .ok_or_else(|| "--routes <path> is required".to_string())?;

    let sys = load_bodies(&bodies_path)?;
    let nodes = load_nodes(&nodes_path, &sys)?;
    let node_map = node_map(&nodes)?;
    let routes = load_routes(&routes_path, &node_map)?;

    let mut cfg = PrecomputeConfig::default();
    cfg.departure_samples = args.departure_samples;
    cfg.tof_samples = args.tof_samples;
    cfg.tof_lower_factor = args.tof_lower_factor;
    cfg.tof_upper_factor = args.tof_upper_factor;
    cfg.high_dv_factor = args.high_dv_factor;
    cfg.normal_score_alpha = args.normal_score_alpha;
    cfg.allow_long_way = !args.short_only;

    let mut tables = Vec::new();
    for r in &routes {
        let leg = build_route_leg_from_def(r, &node_map, &sys, cfg)?;
        tables.push(leg.table);
    }

    if args.per_route {
        fs::create_dir_all(&args.output)
            .map_err(|e| format!("create output dir {}: {}", args.output.display(), e))?;
        for t in &tables {
            let mut path = args.output.clone();
            path.push(format!("{}.json", t.route_id));
            let file =
                fs::File::create(&path).map_err(|e| format!("create {}: {}", path.display(), e))?;
            serde_json::to_writer_pretty(file, &t)
                .map_err(|e| format!("write {}: {}", path.display(), e))?;
        }
        println!(
            "Wrote {} route tables to directory {}",
            tables.len(),
            args.output.display()
        );
    } else {
        let file = fs::File::create(&args.output)
            .map_err(|e| format!("create {}: {}", args.output.display(), e))?;
        serde_json::to_writer_pretty(file, &tables)
            .map_err(|e| format!("write {}: {}", args.output.display(), e))?;
        println!(
            "Wrote {} route tables to bundle {}",
            tables.len(),
            args.output.display()
        );
    }

    Ok(())
}

fn parse_args<I: Iterator<Item = String>>(mut it: I) -> Result<Args, String> {
    let mut args = Args {
        output: PathBuf::from("routes_out.json"),
        departure_samples: 64,
        tof_samples: 64,
        tof_lower_factor: 0.7,
        tof_upper_factor: 1.5,
        high_dv_factor: 1.4,
        normal_score_alpha: 0.6,
        short_only: false,
        per_route: false,
        ..Default::default()
    };

    while let Some(flag) = it.next() {
        match flag.as_str() {
            "--bodies" => args.bodies = Some(PathBuf::from(next_value(&mut it, "--bodies")?)),
            "--nodes" => args.nodes = Some(PathBuf::from(next_value(&mut it, "--nodes")?)),
            "--routes" => args.routes = Some(PathBuf::from(next_value(&mut it, "--routes")?)),
            "--output" => args.output = PathBuf::from(next_value(&mut it, "--output")?),
            "--departure-samples" => {
                args.departure_samples = parse_num(
                    &next_value(&mut it, "--departure-samples")?,
                    "--departure-samples",
                )?
            }
            "--tof-samples" => {
                args.tof_samples =
                    parse_num(&next_value(&mut it, "--tof-samples")?, "--tof-samples")?
            }
            "--tof-lower-factor" => {
                args.tof_lower_factor = parse_num(
                    &next_value(&mut it, "--tof-lower-factor")?,
                    "--tof-lower-factor",
                )?
            }
            "--tof-upper-factor" => {
                args.tof_upper_factor = parse_num(
                    &next_value(&mut it, "--tof-upper-factor")?,
                    "--tof-upper-factor",
                )?
            }
            "--high-dv-factor" => {
                args.high_dv_factor = parse_num(
                    &next_value(&mut it, "--high-dv-factor")?,
                    "--high-dv-factor",
                )?
            }
            "--normal-score-alpha" => {
                args.normal_score_alpha = parse_num(
                    &next_value(&mut it, "--normal-score-alpha")?,
                    "--normal-score-alpha",
                )?
            }
            "--short-only" => args.short_only = true,
            "--per-route" => args.per_route = true,
            other => return Err(format!("unknown flag {}", other)),
        }
    }
    Ok(args)
}

fn next_value(it: &mut impl Iterator<Item = String>, flag: &str) -> Result<String, String> {
    it.next().ok_or_else(|| format!("{} expects a value", flag))
}

fn parse_num<T: std::str::FromStr>(s: &str, flag: &str) -> Result<T, String> {
    s.parse::<T>()
        .map_err(|_| format!("could not parse {} value '{}'", flag, s))
}
