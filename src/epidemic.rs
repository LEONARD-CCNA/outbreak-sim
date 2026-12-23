//! A disease moving through communities, a day at a time.
//!
//! People are susceptible, then infected but not yet passing it on, then infectious, then immune. Everyone in a group
//! runs the same risk on the same day, so it is enough to count people, and a community of 100,000 takes no longer than
//! one of 100. The two middle stages have two steps each, so that how long they last varies less than a coin toss.

use crate::random::Rng;
use crate::stats::Tally;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Protection {
    /// Every vaccinated person is less likely to catch it each time.
    Partial,
    /// Some vaccinated people can't catch it at all, and the rest are not protected.
    AllOrNothing,
}

#[derive(Clone, Copy, Debug)]
pub struct Disease {
    /// How many people one case infects when nobody is immune.
    pub r0: f64,
    /// How much that differs between communities: the standard deviation of its logarithm.
    pub r0_spread: f64,
    pub days_before_infectious: f64,
    pub days_infectious: f64,
    /// Cases that arrive in each community from outside at the start.
    pub first_cases: u32,
    /// The share of contacts that are with people from any community rather than one's own.
    pub visits: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct Vaccine {
    /// How much less likely a vaccinated person is to catch it.
    pub protects: f64,
    /// How much less a vaccinated person who catches it anyway passes on.
    pub blocks: f64,
    pub protection: Protection,
}

/// The three kinds of people in a community, in this order everywhere.
pub const VACCINATED: usize = 0;
/// Agreed to take part, and did not get the vaccine.
pub const CONTROL: usize = 1;
/// Did not agree to take part.
pub const OUTSIDE: usize = 2;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Community {
    pub people: [u32; 3],
}

#[derive(Clone, Copy, Default)]
struct Group {
    people: u32,
    susceptible: u32,
    waiting: [u32; 2],
    infectious: [u32; 2],
    vaccinated: bool,
    infected: u32,
}

/// What happened in one community.
#[derive(Clone, Debug, PartialEq)]
pub struct Outcome {
    pub groups: [Tally; 3],
    /// New infections on each day.
    pub daily: Vec<u32>,
}

impl Outcome {
    pub fn everyone(&self) -> Tally {
        self.groups[0] + self.groups[1] + self.groups[2]
    }

    pub fn took_part(&self) -> Tally {
        self.groups[VACCINATED] + self.groups[CONTROL]
    }
}

/// Runs until nobody carries the disease any more, or for two years.
pub fn run(disease: &Disease, vaccine: &Vaccine, communities: &[Community], rng: &mut Rng) -> Vec<Outcome> {
    // With two steps, each has half the days, and the chance of leaving on any day is one over that.
    let leave_waiting = (2.0 / disease.days_before_infectious).min(1.0);
    let leave_infectious = (2.0 / disease.days_infectious).min(1.0);
    // The spread is evened out so that the average r0 stays what was asked for.
    let per_day: Vec<f64> =
        communities.iter().map(|_| disease.r0 / (2.0 / leave_infectious) * (disease.r0_spread * rng.normal() - disease.r0_spread.powi(2) / 2.0).exp()).collect();
    let mut groups: Vec<[Group; 3]> = communities.iter().map(|c| settle(c, vaccine, rng)).collect();
    let mut daily = vec![Vec::new(); communities.len()];
    for (community, days) in groups.iter_mut().zip(&mut daily) {
        days.push(bring_in(community, disease.first_cases, rng));
    }

    let sizes: Vec<f64> = communities.iter().map(|c| f64::from(c.people.iter().sum::<u32>()).max(1.0)).collect();
    let everyone: f64 = sizes.iter().sum();
    for _ in 1..730 {
        if groups.iter().flatten().all(|g| g.waiting == [0, 0] && g.infectious == [0, 0]) {
            break;
        }
        // Someone infectious who is vaccinated counts for less.
        let danger: Vec<f64> =
            groups.iter().map(|c| c.iter().map(|g| f64::from(g.infectious[0] + g.infectious[1]) * if g.vaccinated { 1.0 - vaccine.blocks } else { 1.0 }).sum()).collect();
        let abroad: f64 = danger.iter().zip(&per_day).map(|(d, rate)| d * rate).sum::<f64>() / everyone;
        for (i, community) in groups.iter_mut().enumerate() {
            let force = (1.0 - disease.visits) * per_day[i] * danger[i] / sizes[i] + disease.visits * abroad;
            let mut today = 0;
            for g in community {
                let less = if g.vaccinated && vaccine.protection == Protection::Partial { 1.0 - vaccine.protects } else { 1.0 };
                // Everyone moves on at once, so nobody passes through two stages in a day.
                let caught = rng.binomial(g.susceptible, 1.0 - (-force * less).exp());
                let on = [rng.binomial(g.waiting[0], leave_waiting), rng.binomial(g.waiting[1], leave_waiting)];
                let off = [rng.binomial(g.infectious[0], leave_infectious), rng.binomial(g.infectious[1], leave_infectious)];
                g.susceptible -= caught;
                g.waiting = [g.waiting[0] + caught - on[0], g.waiting[1] + on[0] - on[1]];
                g.infectious = [g.infectious[0] + on[1] - off[0], g.infectious[1] + off[0] - off[1]];
                g.infected += caught;
                today += caught;
            }
            daily[i].push(today);
        }
    }
    groups.iter().zip(daily).map(|(c, daily)| Outcome { groups: c.map(|g| Tally { cases: g.infected, people: g.people }), daily }).collect()
}

fn settle(community: &Community, vaccine: &Vaccine, rng: &mut Rng) -> [Group; 3] {
    std::array::from_fn(|kind| {
        let people = community.people[kind];
        let vaccinated = kind == VACCINATED;
        let immune = if vaccinated && vaccine.protection == Protection::AllOrNothing { rng.binomial(people, vaccine.protects) } else { 0 };
        Group { people, susceptible: people - immune, vaccinated, ..Group::default() }
    })
}

/// The first cases are people who were still susceptible, picked at random. They count as cases.
fn bring_in(community: &mut [Group; 3], cases: u32, rng: &mut Rng) -> u32 {
    let mut left = cases.min(community.iter().map(|g| g.susceptible).sum());
    let started = left;
    while left > 0 {
        let mut pick = (rng.uniform() * f64::from(community.iter().map(|g| g.susceptible).sum::<u32>())) as u32;
        for g in &mut *community {
            if pick < g.susceptible {
                g.susceptible -= 1;
                g.waiting[0] += 1;
                g.infected += 1;
                left -= 1;
                break;
            }
            pick -= g.susceptible;
        }
    }
    started
}

/// The share of people who catch it in the end in one large community, from the equation s = exp(-r0 (1 - s)) for the
/// share s that escapes. `immune` of them were immune from the start.
pub fn final_size(r0: f64, immune: f64) -> f64 {
    let at_risk = 1.0 - immune;
    let mut infected = at_risk;
    for _ in 0..10_000 {
        infected = at_risk * (1.0 - (-r0 * infected).exp());
    }
    infected
}
