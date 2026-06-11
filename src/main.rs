use bevy::input::ButtonInput;
use bevy::prelude::*;
use bevy::ui::{PositionType, UiRect};
use bevy_pancam::{PanCam, PanCamPlugin};
use impulse::orbital_mechanics::{
    assets::load_bodies,
    astro_core::DAY,
    route_precompute::{build_frontier_table, PrecomputeConfig},
    strategic_graph_def::RouteId,
    strategic_routes::query_frontier_budget,
};

#[derive(Resource)]
struct DemoTime {
    t_now: f64,
    autoplay: bool,
}

#[derive(Resource)]
struct LogTimer(Timer);

#[derive(Resource)]
struct UiHandles {
    text: Entity,
}

#[derive(Resource)]
struct FrontierRes(impulse::orbital_mechanics::route_precompute::FrontierTable);

#[derive(Resource)]
struct DemoBudget {
    dv_budget: f64,
}

fn main() {
    App::new()
        .add_plugins((DefaultPlugins, PanCamPlugin::default()))
        .add_systems(Startup, (setup_demo, setup_ui))
        .add_systems(Update, (advance_time, log_sample, update_ui))
        .run();
}

fn setup_demo(mut commands: Commands) {
    let sys = load_bodies("assets/bodies.json").expect("load bodies.json");

    let route_id: RouteId = "earth_to_mars".into();

    let mut cfg = PrecomputeConfig::default();
    cfg.departure_samples = 96;
    cfg.tof_samples = 96;
    cfg.tof_lower_factor = 0.5;
    cfg.tof_upper_factor = 2.0;
    cfg.high_dv_factor = 2.0; // legacy filter; not used in frontier scoring
    cfg.max_frontier_points = 64;

    // Body-based builder: shared central body (Sun) required by current solver.
    let frontier =
        build_frontier_table(route_id.clone(), &sys, "Earth", "Mars", cfg).expect("build frontier");

    commands.insert_resource(FrontierRes(frontier.clone()));
    commands.insert_resource(DemoTime {
        t_now: 0.0,
        autoplay: true,
    });
    commands.insert_resource(DemoBudget { dv_budget: 9_000.0 });
    commands.insert_resource(LogTimer(Timer::from_seconds(1.0, TimerMode::Repeating)));

    info!(
        "Demo ready: route {} synodic {:.1} days",
        route_id,
        frontier.synodic_period / DAY
    );
}

fn advance_time(
    time: Res<Time>,
    keys: Res<ButtonInput<KeyCode>>,
    mut demo_time: ResMut<DemoTime>,
    mut budget: ResMut<DemoBudget>,
) {
    let step = 5.0 * DAY;
    if keys.just_pressed(KeyCode::Space) {
        demo_time.autoplay = !demo_time.autoplay;
    }
    if keys.pressed(KeyCode::ArrowRight) {
        demo_time.t_now += step;
    }
    if keys.pressed(KeyCode::ArrowLeft) {
        demo_time.t_now -= step;
    }
    if keys.just_pressed(KeyCode::ArrowUp) {
        budget.dv_budget += 500.0;
    }
    if keys.just_pressed(KeyCode::ArrowDown) {
        budget.dv_budget = (budget.dv_budget - 500.0).max(500.0);
    }
    if demo_time.autoplay {
        demo_time.t_now += time.delta_secs_f64() * DAY;
    }
}

fn log_sample(
    mut log_timer: ResMut<LogTimer>,
    time: Res<Time>,
    demo_time: Res<DemoTime>,
    frontier: Res<FrontierRes>,
    budget: Res<DemoBudget>,
) {
    if log_timer.0.tick(time.delta()).just_finished() {
        if let Some(res) = query_frontier_budget(
            &frontier.0,
            0.0,
            demo_time.t_now,
            budget.dv_budget,
            0.5,
        ) {
            let fastest = res
                .fastest_within_budget
                .as_ref()
                .unwrap_or(&res.min_dv);
            info!(
                "[log] t={:.1} d | budget {:.1} km/s | fastest TOF {:.1} d dv {:.2} km/s | min-dv {:.2} km/s",
                demo_time.t_now / DAY,
                budget.dv_budget / 1000.0,
                fastest.tof / DAY,
                fastest.dv_total / 1000.0,
                res.min_dv.dv_total / 1000.0,
            );
        } else {
            info!("t={:.1} d | no sample", demo_time.t_now / DAY);
        }
    }
}

fn setup_ui(mut commands: Commands) {
    commands.spawn((Camera2d, PanCam::default()));

    let text = commands
        .spawn((
            Node {
                position_type: PositionType::Absolute,
                left: Val::Px(16.0),
                top: Val::Px(16.0),
                padding: UiRect::all(Val::Px(8.0)),
                row_gap: Val::Px(4.0),
                ..Default::default()
            },
            BackgroundColor(Color::srgba(0.05, 0.05, 0.08, 0.7)),
            Text::new("Loading..."),
            TextFont {
                font_size: 18.0,
                ..Default::default()
            },
            TextColor(Color::WHITE),
            TextLayout::default(),
            Name::new("OverlayText"),
        ))
        .id();

    commands.insert_resource(UiHandles { text });
}

fn update_ui(
    frontier: Res<FrontierRes>,
    budget: Res<DemoBudget>,
    demo_time: Res<DemoTime>,
    mut query: Query<&mut Text>,
    ui: Res<UiHandles>,
) {
    let mut text = if let Ok(t) = query.get_mut(ui.text) {
        t
    } else {
        return;
    };

    let syn = frontier.0.synodic_period / DAY;
    let res = query_frontier_budget(&frontier.0, 0.0, demo_time.t_now, budget.dv_budget, 0.5);

    let fmt_sample = |name: &str, s: Option<&impulse::orbital_mechanics::route_precompute::CandidateSample>| {
        if let Some(s) = s {
            format!(
                "{name}: TOF {:6.1} d | Δv {:5.2} km/s | residual {:4.2e} | fallback {} | branch {:?}",
                s.tof / DAY,
                s.dv_total / 1000.0,
                s.residual,
                s.fallback_used,
                s.branch
            )
        } else {
            format!("{name}: n/a")
        }
    };

    let lines = match res {
        Some(res) => vec![
            format!(
                "Earth → Mars | t={:.1} d | synodic ≈ {:.1} d | autoplay {} (space)",
                demo_time.t_now / DAY,
                syn,
                if demo_time.autoplay { "on" } else { "off" }
            ),
            format!("←/→ step 5 days | ↑/↓ budget ±500 m/s | budget = {:.1} km/s", budget.dv_budget / 1000.0),
            fmt_sample("Min dv", Some(&res.min_dv)),
            fmt_sample("Fastest≤budget", res.fastest_within_budget.as_ref()),
            fmt_sample("Balanced", Some(&res.balanced)),
        ],
        None => vec!["No frontier data".to_string()],
    };

    text.0 = lines.join("\n");
}
