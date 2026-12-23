//! Two ways to test a vaccine: draw lots for each person, or for each community.

use std::sync::atomic::{AtomicU64, Ordering};
use std::thread;

use crate::epidemic::{self, CONTROL, Community, Disease, OUTSIDE, Outcome, VACCINATED, Vaccine};
use crate::random::Rng;
use crate::stats::{Reduction, Tally, by_community, by_person, within_community};

#[derive(Clone, Copy, Debug)]
pub struct Plan {
    /// Communities on each side.
    pub communities: usize,
    pub people: u32,
    /// The share of people who agree to take part.
    pub uptake: f64,
}

/// What a trial of communities can tell. The names are those of Halloran and Struchiner (1991).
#[derive(Clone, Copy, Debug)]
pub struct Effects {
    /// Vaccinated people against the others who live beside them.
    pub direct: Option<Reduction>,
    /// People who were not vaccinated: those with vaccinated neighbours against those without.
    pub indirect: Option<Reduction>,
    /// Vaccinated people with vaccinated neighbours, against people with neither.
    pub total: Option<Reduction>,
    /// Everyone in a vaccinated community against everyone in the others.
    pub overall: Option<Reduction>,
    /// The overall effect again, worked out as if every person were separate evidence.
    pub naive: Option<Reduction>,
}

pub struct CommunityTrial {
    pub vaccine: Vec<Outcome>,
    pub control: Vec<Outcome>,
}

impl CommunityTrial {
    /// Lots are drawn, half the communities get the vaccine, and the disease comes to all of them.
    pub fn run(plan: &Plan, disease: &Disease, vaccine: &Vaccine, rng: &mut Rng) -> Self {
        let agree = (f64::from(plan.people) * plan.uptake).round() as u32;
        let mut lots: Vec<bool> = (0..2 * plan.communities).map(|i| i < plan.communities).collect();
        rng.shuffle(&mut lots);
        let communities: Vec<Community> = lots
            .iter()
            .map(|&chosen| {
                let mut people = [0, 0, plan.people - agree];
                people[if chosen { VACCINATED } else { CONTROL }] = agree;
                Community { people }
            })
            .collect();
        let mut trial = Self { vaccine: Vec::new(), control: Vec::new() };
        for (outcome, chosen) in epidemic::run(disease, vaccine, &communities, rng).into_iter().zip(lots) {
            if chosen { trial.vaccine.push(outcome) } else { trial.control.push(outcome) }
        }
        trial
    }

    pub fn effects(&self) -> Effects {
        let pick = |side: &[Outcome], group: usize| -> Vec<Tally> { side.iter().map(|o| o.groups[group]).collect() };
        let all = |side: &[Outcome]| -> Vec<Tally> { side.iter().map(Outcome::everyone).collect() };
        let sum = |side: &[Outcome]| all(side).into_iter().fold(Tally::default(), |a, b| a + b);
        Effects {
            direct: within_community(&pick(&self.vaccine, VACCINATED), &pick(&self.vaccine, OUTSIDE)),
            indirect: by_community(&pick(&self.vaccine, OUTSIDE), &pick(&self.control, OUTSIDE)),
            total: by_community(&pick(&self.vaccine, VACCINATED), &pick(&self.control, CONTROL)),
            overall: by_community(&all(&self.vaccine), &all(&self.control)),
            naive: by_person(sum(&self.vaccine), sum(&self.control)),
        }
    }
}

/// The other design, with the same people: in every community, half of those who agree get the vaccine.
pub fn run_by_person(plan: &Plan, disease: &Disease, vaccine: &Vaccine, rng: &mut Rng) -> Vec<Outcome> {
    let agree = (f64::from(plan.people) * plan.uptake).round() as u32;
    let half = agree / 2;
    epidemic::run(disease, vaccine, &vec![Community { people: [half, agree - half, plan.people - agree] }; 2 * plan.communities], rng)
}

pub fn effect_by_person(outcomes: &[Outcome]) -> Option<Reduction> {
    let sum = |group: usize| outcomes.iter().fold(Tally::default(), |all, o| all + o.groups[group]);
    by_person(sum(VACCINATED), sum(CONTROL))
}

/// Runs something many times over all the processors. Run number n always gets the same random numbers, so the answer
/// does not depend on how many processors there are.
pub fn many<T: Send>(runs: u64, seed: u64, work: impl Fn(&mut Rng) -> T + Sync) -> Vec<T> {
    let next = AtomicU64::new(0);
    let workers = thread::available_parallelism().map_or(1, usize::from);
    let mut found: Vec<(u64, T)> = thread::scope(|scope| {
        let handles: Vec<_> = (0..workers)
            .map(|_| {
                scope.spawn(|| {
                    let mut mine = Vec::new();
                    loop {
                        let number = next.fetch_add(1, Ordering::Relaxed);
                        if number >= runs {
                            return mine;
                        }
                        mine.push((number, work(&mut Rng::for_run(seed, number))));
                    }
                })
            })
            .collect();
        handles.into_iter().flat_map(|h| h.join().expect("a run stopped")).collect()
    });
    found.sort_by_key(|(number, _)| *number);
    found.into_iter().map(|(_, result)| result).collect()
}
