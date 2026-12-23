use outbreak_sim::epidemic::{CONTROL, Community, Disease, OUTSIDE, Outcome, Protection, VACCINATED, Vaccine, final_size, run};
use outbreak_sim::random::Rng;
use outbreak_sim::stats::{Tally, by_person};
use outbreak_sim::trial::{CommunityTrial, Plan, effect_by_person, many, run_by_person};

const DISEASE: Disease = Disease { r0: 2.0, r0_spread: 0.0, days_before_infectious: 4.0, days_infectious: 5.0, first_cases: 50, visits: 0.0 };
const VACCINE: Vaccine = Vaccine { protects: 0.6, blocks: 0.0, protection: Protection::Partial };
const PLAN: Plan = Plan { communities: 10, people: 400, uptake: 0.7 };

fn near(got: f64, wanted: f64, within: f64) {
    assert!((got - wanted).abs() <= within, "{got} is not {wanted}");
}

fn one(disease: &Disease, vaccine: &Vaccine, people: [u32; 3], seed: u64) -> Outcome {
    run(disease, vaccine, &[Community { people }], &mut Rng::new(seed)).remove(0)
}

#[test]
fn a_large_outbreak_ends_where_theory_says() {
    for r0 in [1.4, 2.0, 3.5] {
        let disease = Disease { r0, ..DISEASE };
        near(one(&disease, &VACCINE, [0, 0, 200_000], 1).everyone().rate(), final_size(r0, 0.0), 0.012);
        // Half have a vaccine that works fully for 60% of them, so 30% are immune.
        let vaccine = Vaccine { protection: Protection::AllOrNothing, ..VACCINE };
        near(one(&disease, &vaccine, [100_000, 0, 100_000], 2).everyone().rate(), final_size(r0, 0.3), 0.02);
    }
    near(final_size(2.0, 0.0), 0.7968, 0.0001);
    assert!(final_size(0.9, 0.0) < 1e-6);
}

#[test]
fn it_cannot_take_hold_once_enough_are_immune() {
    let vaccine = Vaccine { protects: 1.0, ..VACCINE };
    let below = one(&DISEASE, &vaccine, [70_000, 0, 130_000], 3).everyone().rate(); // 35%, and half are needed
    let above = one(&DISEASE, &vaccine, [120_000, 0, 80_000], 3).everyone().rate(); // 60%
    assert!(below > 0.2 && above < 0.005, "{below} {above}");
    // A vaccine that only stops people passing it on protects everyone but the person who has it.
    let blocker = Vaccine { protects: 0.0, blocks: 1.0, protection: Protection::Partial };
    assert!(one(&DISEASE, &blocker, [120_000, 0, 80_000], 3).everyone().rate() < 0.005);
}

#[test]
fn nobody_appears_or_disappears() {
    let disease = Disease { r0_spread: 0.5, first_cases: 3, visits: 0.1, ..DISEASE };
    for seed in 0..200 {
        let communities = [Community { people: [30, 40, 50] }, Community { people: [0, 0, 2] }, Community { people: [200, 0, 1] }];
        for (outcome, community) in run(&disease, &VACCINE, &communities, &mut Rng::new(seed)).iter().zip(communities) {
            assert_eq!(outcome.groups.map(|g| g.people), community.people);
            assert!(outcome.groups.iter().all(|g| g.cases <= g.people));
            assert_eq!(outcome.everyone().cases, outcome.daily.iter().sum::<u32>());
            assert_eq!(outcome.daily[0], community.people.iter().sum::<u32>().min(3));
        }
    }
}

#[test]
fn communities_only_infect_each_other_through_visits() {
    let safe = Vaccine { protects: 1.0, ..VACCINE };
    let communities = [Community { people: [0, 0, 5000] }, Community { people: [2500, 0, 2500] }];
    let ill = |visits: f64| run(&Disease { visits, first_cases: 20, ..DISEASE }, &safe, &communities, &mut Rng::new(9))[1].groups[OUTSIDE].rate();
    assert!(ill(0.3) > 3.0 * ill(0.0), "{} {}", ill(0.3), ill(0.0));
}

#[test]
fn a_perfect_vaccine_for_all_leaves_only_the_control_side_ill() {
    let plan = Plan { uptake: 1.0, ..PLAN };
    let disease = Disease { first_cases: 5, ..DISEASE };
    let trial = CommunityTrial::run(&plan, &disease, &Vaccine { protects: 1.0, ..VACCINE }, &mut Rng::new(1));
    assert_eq!((10, 10), (trial.vaccine.len(), trial.control.len()));
    assert!(trial.vaccine.iter().all(|o| o.everyone() == Tally { cases: 5, people: 400 } && o.groups[CONTROL].people == 0));
    assert!(trial.control.iter().all(|o| o.groups[VACCINATED].people == 0));
    assert!(trial.effects().overall.unwrap().estimate > 0.9);
}

#[test]
fn the_effects_come_out_in_the_right_order() {
    let effects = many(150, 4, |rng| {
        let t = CommunityTrial::run(&PLAN, &DISEASE, &VACCINE, rng);
        let ill = |side: &[Outcome], group: usize| {
            side.iter().map(|o| f64::from(o.groups[group].cases)).sum::<f64>() / side.iter().map(|o| f64::from(o.groups[group].people)).sum::<f64>()
        };
        [ill(&t.vaccine, VACCINATED), ill(&t.vaccine, OUTSIDE), ill(&t.control, CONTROL), ill(&t.control, OUTSIDE)]
    });
    let average = |i: usize| effects.iter().map(|e| e[i]).sum::<f64>() / 150.0;
    let (direct, indirect, total) = (1.0 - average(0) / average(1), 1.0 - average(1) / average(3), 1.0 - average(0) / average(2));
    assert!(indirect > 0.1 && direct > 0.2 && total > direct && total > indirect, "{direct} {indirect} {total}");
    near(1.0 - total, (1.0 - direct) * (1.0 - indirect), 0.01); // Halloran and Struchiner: the two multiply
    near(average(2), average(3), 0.01); // agreeing to take part changes nothing by itself
}

#[test]
fn a_vaccine_that_does_nothing_is_seldom_found_by_community_and_often_by_person() {
    let useless = Vaccine { protects: 0.0, blocks: 0.0, protection: Protection::Partial };
    let disease = Disease { first_cases: 3, r0_spread: 0.2, ..DISEASE };
    let effects = many(1000, 5, |rng| CommunityTrial::run(&PLAN, &disease, &useless, rng).effects());
    let found = |p: Vec<f64>| p.iter().filter(|&&p| p < 0.05).count();
    let (community, person) = (found(effects.iter().filter_map(|e| e.overall.map(|r| r.p)).collect()), found(effects.iter().filter_map(|e| e.naive.map(|r| r.p)).collect()));
    assert!(community < 70, "{community} of 1000");
    assert!(person > 600, "{person} of 1000");
    // Within a community the comparison is fair. A trial that draws lots for each person is right about 95% of the time.
    let direct = found(effects.iter().filter_map(|e| e.direct.map(|r| r.p)).collect());
    assert!((20..90).contains(&direct), "{direct} of 1000");
    let lots = found(many(1000, 6, |rng| effect_by_person(&run_by_person(&PLAN, &disease, &useless, rng)).map_or(1.0, |r| r.p)));
    assert!((10..80).contains(&lots), "{lots} of 1000");
}

#[test]
fn runs_are_the_same_every_time() {
    let work = |rng: &mut Rng| CommunityTrial::run(&PLAN, &DISEASE, &VACCINE, rng).vaccine;
    let first = many(40, 8, work);
    assert_eq!(first, many(40, 8, work));
    assert_eq!(first[17], work(&mut Rng::for_run(8, 17)));
    assert_ne!(first[17], first[18]);
}

#[test]
fn by_person_agrees_with_itself_either_way_round() {
    let (a, b) = (Tally { cases: 30, people: 300 }, Tally { cases: 60, people: 300 });
    let (one, other) = (by_person(a, b).unwrap(), by_person(b, a).unwrap());
    near((1.0 - one.estimate) * (1.0 - other.estimate), 1.0, 1e-12);
    near(one.p, other.p, 1e-12);
}

#[test]
fn neighbours_are_compared_with_neighbours_and_communities_with_communities() {
    let trial = CommunityTrial::run(&PLAN, &DISEASE, &VACCINE, &mut Rng::new(11));
    let rates = |side: &[Outcome], group: usize| side.iter().map(|o| o.groups[group].rate()).sum::<f64>() / 10.0;
    let effects = trial.effects();
    near(effects.direct.unwrap().estimate, 1.0 - rates(&trial.vaccine, VACCINATED) / rates(&trial.vaccine, OUTSIDE), 1e-12);
    near(effects.indirect.unwrap().estimate, 1.0 - rates(&trial.vaccine, OUTSIDE) / rates(&trial.control, OUTSIDE), 1e-12);
    near(effects.total.unwrap().estimate, 1.0 - rates(&trial.vaccine, VACCINATED) / rates(&trial.control, CONTROL), 1e-12);
    // Moving the control communities can change what is measured against them, and not what is measured at home.
    let other = CommunityTrial {
        vaccine: trial.vaccine.clone(),
        control: trial.control.iter().map(|o| Outcome { groups: o.groups.map(|g| Tally { cases: g.cases / 2, ..g }), daily: vec![] }).collect(),
    }
    .effects();
    assert_eq!(other.direct, effects.direct);
    assert_ne!(other.indirect.unwrap(), effects.indirect.unwrap());
}
