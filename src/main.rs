use std::collections::HashMap;
use std::fs;
use std::process::ExitCode;

use outbreak_sim::chart::{Chart, Line};
use outbreak_sim::epidemic::{self, CONTROL, Community, Disease, OUTSIDE, Protection, VACCINATED, Vaccine, final_size};
use outbreak_sim::random::Rng;
use outbreak_sim::stats::{Reduction, Tally, communities_needed, design_effect, likeness, mean, variance};
use outbreak_sim::trial::{CommunityTrial, Effects, Plan, effect_by_person, many, run_by_person};

const HELP: &str = "\
outbreak: vaccine trials in whole communities, simulated

  outbreak trial      one trial of communities, and the same people in a trial that draws lots for each person
  outbreak compare    what the two kinds of trial find on average, and what they miss
  outbreak power      how many communities it takes, and what goes wrong when people are counted one by one
  outbreak coverage   how many must be vaccinated before the others are safe too
  outbreak visits     what happens when people from different communities mix

Settings, with what they are if you leave them out:
  --communities 20      on each side              --r0 2              people one case infects
  --people 500          in each community         --spread 0.2        how much r0 differs between communities
  --uptake 70%          agree to take part        --infectious 5      days
  --protects 60%        the vaccine's protection  --waiting 4         days between infection and infectious
  --blocks 0%           less passed on after it   --first 3           cases that start it in each community
  --protection partial  or all-or-nothing         --visits 0%         contacts with other communities
  --runs 1000           trials to average over    --seed 1
  --chart FILE.svg      draw it (coverage and visits)
";

struct Settings {
    plan: Plan,
    disease: Disease,
    vaccine: Vaccine,
    runs: u64,
    seed: u64,
    chart: Option<String>,
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let work = match args.first().map(String::as_str) {
        Some("trial") => trial,
        Some("compare") => compare,
        Some("power") => power,
        Some("coverage") => coverage,
        Some("visits") => visits,
        _ => {
            eprint!("{HELP}");
            return ExitCode::from(2);
        }
    };
    match read_settings(&args[1..]).and_then(|s| work(&s)) {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("{message}");
            ExitCode::FAILURE
        }
    }
}

fn read_settings(args: &[String]) -> Result<Settings, String> {
    let mut given: HashMap<&str, &str> = HashMap::new();
    for pair in args.chunks(2) {
        let [name, value] = pair else { return Err(format!("{} needs a value.", pair[0])) };
        given.insert(name.strip_prefix("--").ok_or_else(|| format!("I don't know what {name} means."))?, value);
    }
    let mut number = |name: &str, usual: f64, least: f64, most: f64| -> Result<f64, String> {
        let Some(text) = given.remove(name) else { return Ok(usual) };
        let value = match text.strip_suffix('%') {
            Some(percent) => percent.parse::<f64>().map(|p| p / 100.0),
            None => text.parse(),
        };
        value.ok().filter(|v| (least..=most).contains(v)).ok_or_else(|| {
            if most <= 1.0 { format!("--{name} has to be from {:.0}% to {:.0}%.", least * 100.0, most * 100.0) } else { format!("--{name} has to be from {least} to {most}.") }
        })
    };
    let plan =
        Plan { communities: number("communities", 20.0, 1.0, 1000.0)? as usize, people: number("people", 500.0, 10.0, 1e6)? as u32, uptake: number("uptake", 0.7, 0.0, 1.0)? };
    let disease = Disease {
        r0: number("r0", 2.0, 0.0, 20.0)?,
        r0_spread: number("spread", 0.2, 0.0, 2.0)?,
        days_before_infectious: number("waiting", 4.0, 2.0, 60.0)?,
        days_infectious: number("infectious", 5.0, 2.0, 60.0)?,
        first_cases: number("first", 3.0, 1.0, 1e6)? as u32,
        visits: number("visits", 0.0, 0.0, 1.0)?,
    };
    let (protects, blocks) = (number("protects", 0.6, 0.0, 1.0)?, number("blocks", 0.0, 0.0, 1.0)?);
    let (runs, seed) = (number("runs", 1000.0, 10.0, 1e6)? as u64, number("seed", 1.0, 0.0, 1e15)? as u64);
    let protection = match given.remove("protection") {
        None | Some("partial") => Protection::Partial,
        Some("all-or-nothing") => Protection::AllOrNothing,
        Some(other) => return Err(format!("--protection is partial or all-or-nothing, not {other}.")),
    };
    let chart = given.remove("chart").map(str::to_owned);
    match given.keys().next() {
        Some(name) => Err(format!("There is no setting called --{name}.")),
        None => Ok(Settings { plan, disease, vaccine: Vaccine { protects, blocks, protection }, runs, seed, chart }),
    }
}

fn percent(share: f64) -> String {
    let text = format!("{:.0}%", share * 100.0);
    if text == "-0%" { "0%".into() } else { text }
}

fn describe(s: &Settings) {
    println!("{} communities of {} people, half of them vaccinated. {} of people agree to take part.\n", 2 * s.plan.communities, s.plan.people, percent(s.plan.uptake));
}

fn row(name: &str, effect: Option<Reduction>) {
    match effect {
        Some(r) => println!(
            "{name:<44}{:>6}   {:>5} to {:<5}  {}",
            percent(r.estimate),
            percent(r.low),
            percent(r.high),
            if r.p < 0.001 { "< 0.001".into() } else { format!("{:.3}", r.p) }
        ),
        None => println!("{name:<44}too few cases to say"),
    }
}

fn trial(s: &Settings) -> Result<(), String> {
    describe(s);
    let result = CommunityTrial::run(&s.plan, &s.disease, &s.vaccine, &mut Rng::for_run(s.seed, 0));
    let (ill, control) = [&result.vaccine, &result.control].map(|side| side.iter().fold(Tally::default(), |all, o| all + o.everyone())).into();
    println!("Caught it: {} in the vaccinated communities, {} in the others.\n", percent(ill.rate()), percent(control.rate()));
    let e = result.effects();
    println!("{:<44}{:>6}   {:<15} p", "Lots drawn for communities", "fewer", "95% sure");
    row("  vaccinated, against their own neighbours", e.direct);
    row("  not vaccinated, but their neighbours are", e.indirect);
    row("  vaccinated, against the other communities", e.total);
    row("  everyone, against the other communities", e.overall);
    let person = run_by_person(&s.plan, &s.disease, &s.vaccine, &mut Rng::for_run(s.seed, 0));
    println!("\nLots drawn for each person");
    row("  vaccinated, against their own neighbours", effect_by_person(&person));
    let alike = likeness(&result.control.iter().map(epidemic::Outcome::everyone).collect::<Vec<_>>());
    if s.plan.communities > 1 {
        println!(
            "\nPeople in one community are alike by {alike:.2}, so {} of them tell as much as {:.0} strangers.",
            s.plan.people,
            f64::from(s.plan.people) / design_effect(alike, f64::from(s.plan.people))
        );
    }
    Ok(())
}

fn share_ill(outcomes: &[epidemic::Outcome], group: Option<usize>) -> f64 {
    outcomes.iter().fold(Tally::default(), |all, o| all + group.map_or(o.everyone(), |g| o.groups[g])).rate()
}

/// The effect on average: the reduction in the average number of cases, not the average of the reductions.
fn average_effect(runs: &[(f64, f64)]) -> f64 {
    1.0 - runs.iter().map(|r| r.0).sum::<f64>() / runs.iter().map(|r| r.1).sum::<f64>()
}

fn compare(s: &Settings) -> Result<(), String> {
    describe(s);
    let trials = many(s.runs, s.seed, |rng| {
        let t = CommunityTrial::run(&s.plan, &s.disease, &s.vaccine, rng);
        let person = run_by_person(&s.plan, &s.disease, &s.vaccine, rng);
        [
            (share_ill(&t.vaccine, Some(VACCINATED)), share_ill(&t.vaccine, Some(OUTSIDE))),
            (share_ill(&t.vaccine, Some(OUTSIDE)), share_ill(&t.control, Some(OUTSIDE))),
            (share_ill(&t.vaccine, Some(VACCINATED)), share_ill(&t.control, Some(CONTROL))),
            (share_ill(&t.vaccine, None), share_ill(&t.control, None)),
            (share_ill(&person, Some(VACCINATED)), share_ill(&person, Some(CONTROL))),
        ]
    });
    let effect = |i: usize| percent(average_effect(&trials.iter().map(|t| t[i]).collect::<Vec<_>>()));
    println!("Average of {} trials                          fewer cases\n", s.runs);
    println!("Lots drawn for communities");
    for (i, name) in [
        "vaccinated, against their own neighbours",
        "not vaccinated, but their neighbours are",
        "vaccinated, against the other communities",
        "everyone, against the other communities",
    ]
    .iter()
    .enumerate()
    {
        println!("  {name:<48}{:>6}", effect(i));
    }
    println!("\nLots drawn for each person");
    println!("  {:<48}{:>6}", "vaccinated, against their own neighbours", effect(4));
    println!("  {:<48}{:>6}", "what it does for everyone else", "can't say");
    Ok(())
}

fn found(effect: Option<Reduction>) -> bool {
    effect.is_some_and(|r| r.p < 0.05 && r.estimate > 0.0)
}

fn power(s: &Settings) -> Result<(), String> {
    let useless = Vaccine { protects: 0.0, blocks: 0.0, ..s.vaccine };
    let trials = |communities: usize, vaccine: Vaccine| -> Vec<Effects> {
        let plan = Plan { communities, ..s.plan };
        many(s.runs, s.seed, |rng| CommunityTrial::run(&plan, &s.disease, &vaccine, rng).effects())
    };
    let share = |effects: &[Effects], which: fn(&Effects) -> bool| percent(effects.iter().filter(|e| which(e)).count() as f64 / effects.len() as f64);

    println!("{} trials of each size, with {} people in a community and {} agreeing to take part\n", s.runs, s.plan.people, percent(s.plan.uptake));
    println!("                Finds a vaccine      Finds one that does nothing");
    println!("communities     that works           counting         counting");
    println!("on each side    (overall effect)     communities      people");
    for communities in [3, 5, 8, 12, 20, 30, 50] {
        let (real, nothing) = (trials(communities, s.vaccine), trials(communities, useless));
        println!(
            "{communities:<16}{:<21}{:<17}{}",
            share(&real, |e| found(e.overall)),
            share(&nothing, |e| e.overall.is_some_and(|r| r.p < 0.05)),
            share(&nothing, |e| e.naive.is_some_and(|r| r.p < 0.05))
        );
    }

    // What the usual formula would have asked for, given what a large pilot shows.
    let pilot = CommunityTrial::run(&Plan { communities: 400, ..s.plan }, &s.disease, &s.vaccine, &mut Rng::for_run(s.seed, 0));
    let rates = |side: &[epidemic::Outcome]| side.iter().map(|o| o.everyone().rate()).collect::<Vec<_>>();
    let (vaccine, control) = (rates(&pilot.vaccine), rates(&pilot.control));
    let spread = |rates: &[f64]| variance(rates).sqrt() / mean(rates);
    if mean(&control) > mean(&vaccine) && mean(&vaccine) > 0.0 {
        let needed = communities_needed(mean(&control), mean(&vaccine), f64::from(s.plan.people), f64::midpoint(spread(&control), spread(&vaccine)));
        println!("\nFor an 80% chance the usual formula asks for {:.0} on each side.", needed.ceil());
    }
    println!("A vaccine that does nothing should not be \"found\" more than 5% of the time.");
    Ok(())
}

fn coverage(s: &Settings) -> Result<(), String> {
    let safe = (1.0 - 1.0 / s.disease.r0) / (1.0 - (1.0 - s.vaccine.protects) * (1.0 - s.vaccine.blocks));
    println!("{} runs of one community of {} people at each step\n", s.runs, s.plan.people);
    println!("vaccinated   caught it: everyone   the vaccinated   the others");
    let mut lines = ["Everyone", "Vaccinated", "Not vaccinated"].map(|name| Line { name: name.into(), points: Vec::new() });
    for step in 0..=10 {
        let vaccinated = f64::from(step) / 10.0;
        let people = (f64::from(s.plan.people) * vaccinated).round() as u32;
        let outcomes = many(s.runs, s.seed, |rng| epidemic::run(&s.disease, &s.vaccine, &[Community { people: [people, 0, s.plan.people - people] }], rng).remove(0));
        let ill = [None, Some(VACCINATED), Some(OUTSIDE)].map(|group| share_ill(&outcomes, group));
        let there = [true, step > 0, step < 10];
        let cells: Vec<String> = ill.iter().zip(there).map(|(&share, there)| if there { percent(share) } else { "-".into() }).collect();
        println!("{:<13}{:<23}{:<17}{}", percent(vaccinated), cells[0], cells[1], cells[2]);
        for ((line, share), there) in lines.iter_mut().zip(ill).zip(there) {
            if there {
                line.points.push((vaccinated, share));
            }
        }
    }
    let mark = if s.disease.r0 > 1.0 && safe <= 1.0 {
        println!("\nIn theory it can't take hold above {}.", percent(safe));
        Some((safe, format!("{} in theory", percent(safe))))
    } else {
        println!("\n{}", if s.disease.r0 > 1.0 { "In theory this vaccine can't stop it, even if everyone has it." } else { "In theory it can't take hold at all." });
        None
    };
    println!("With nobody vaccinated, a large outbreak would reach {} in theory.", percent(final_size(s.disease.r0, 0.0)));
    draw(s, &Chart { x: "share of the community that is vaccinated".into(), y: "caught it".into(), lines: lines.into(), mark })
}

fn visits(s: &Settings) -> Result<(), String> {
    describe(s);
    println!("contacts with        fewer cases:");
    println!("other communities    everyone   vaccinated   the others");
    let mut lines = ["Everyone", "Vaccinated", "Not vaccinated"].map(|name| Line { name: name.into(), points: Vec::new() });
    for visits in [0.0, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0] {
        let disease = Disease { visits, ..s.disease };
        let trials = many(s.runs.min(400), s.seed, |rng| {
            let t = CommunityTrial::run(&s.plan, &disease, &s.vaccine, rng);
            [(None, None), (Some(VACCINATED), Some(CONTROL)), (Some(OUTSIDE), Some(OUTSIDE))].map(|(a, b)| (share_ill(&t.vaccine, a), share_ill(&t.control, b)))
        });
        let effects: Vec<f64> = (0..3).map(|i| average_effect(&trials.iter().map(|t| t[i]).collect::<Vec<_>>())).collect();
        println!("{:<21}{:<11}{:<13}{}", percent(visits), percent(effects[0]), percent(effects[1]), percent(effects[2]));
        for (line, effect) in lines.iter_mut().zip(effects) {
            line.points.push((visits, effect.max(0.0)));
        }
    }
    draw(s, &Chart { x: "contacts that are with people from any community".into(), y: "fewer cases".into(), lines: lines.into(), mark: None })
}

fn draw(s: &Settings, chart: &Chart) -> Result<(), String> {
    if let Some(path) = &s.chart {
        fs::write(path, chart.svg()).map_err(|e| format!("{path}: {e}"))?;
        println!("\nDrew {path}.");
    }
    Ok(())
}
