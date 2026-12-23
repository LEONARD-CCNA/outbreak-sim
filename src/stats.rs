//! The statistics of a trial: comparing groups of communities, and working out how many are needed.

/// Lanczos' approximation of the logarithm of the gamma function.
fn ln_gamma(x: f64) -> f64 {
    const C: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let x = x - 1.0;
    let t = x + 7.5;
    let sum = C[0] + (1..9).map(|i| C[i] / (x + i as f64)).sum::<f64>();
    0.5 * std::f64::consts::TAU.ln() + (x + 0.5) * t.ln() - t + sum.ln()
}

/// The regularised incomplete beta function, by Lentz's continued fraction.
fn beta_share(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 || x >= 1.0 {
        return x.clamp(0.0, 1.0);
    }
    if x > (a + 1.0) / (a + b + 2.0) {
        return 1.0 - beta_share(b, a, 1.0 - x);
    }
    let front = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (-x).ln_1p()).exp() / a;
    let (mut c, mut d) = (1.0, 1.0 / (1.0 - (a + b) * x / (a + 1.0)));
    let mut h = d;
    for m in 1..300 {
        let m = f64::from(m);
        for step in [m * (b - m) * x / ((a + 2.0 * m - 1.0) * (a + 2.0 * m)), -(a + m) * (a + b + m) * x / ((a + 2.0 * m) * (a + 2.0 * m + 1.0))] {
            d = 1.0 / (1.0 + step * d);
            c = 1.0 + step / c;
            h *= c * d;
        }
        if (c * d - 1.0).abs() < 1e-14 {
            break;
        }
    }
    front * h
}

/// The chance of a t statistic at least this far from 0, either way, when there is no real difference.
pub fn t_test(t: f64, degrees: f64) -> f64 {
    beta_share(degrees / 2.0, 0.5, degrees / (degrees + t * t))
}

/// The t value that is only passed 5 times in 100.
pub fn t_95(degrees: f64) -> f64 {
    let (mut low, mut high) = (0.0, 1000.0);
    for _ in 0..80 {
        let middle = f64::midpoint(low, high);
        if t_test(middle, degrees) > 0.05 { low = middle } else { high = middle }
    }
    high
}

pub fn mean(values: &[f64]) -> f64 {
    values.iter().sum::<f64>() / values.len() as f64
}

/// The usual estimate of the variance, which divides by one less than the number of values.
pub fn variance(values: &[f64]) -> f64 {
    let middle = mean(values);
    values.iter().map(|v| (v - middle).powi(2)).sum::<f64>() / (values.len() as f64 - 1.0)
}

/// How much lower the risk is in one group than in another. 0.6 means 60% fewer cases.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Reduction {
    pub estimate: f64,
    pub low: f64,
    pub high: f64,
    /// The chance of seeing at least this much when nothing is going on.
    pub p: f64,
}

/// People infected, out of people.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Tally {
    pub cases: u32,
    pub people: u32,
}

impl Tally {
    pub fn rate(self) -> f64 {
        if self.people == 0 { 0.0 } else { f64::from(self.cases) / f64::from(self.people) }
    }
}

impl std::ops::Add for Tally {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        Self { cases: self.cases + other.cases, people: self.people + other.people }
    }
}

fn from_log_ratio(log_ratio: f64, error: f64, degrees: f64) -> Reduction {
    let far = t_95(degrees) * error;
    Reduction { estimate: 1.0 - log_ratio.exp(), low: 1.0 - (log_ratio + far).exp(), high: 1.0 - (log_ratio - far).exp(), p: t_test(log_ratio / error, degrees) }
}

/// The right way for a trial of communities. Each one counts as a single result, however many live there, because
/// neighbours catch the disease from each other and are not separate evidence (Hayes and Moulton).
///
/// Nothing can be said when a side has fewer than 2 communities, or no cases at all.
pub fn by_community(vaccine: &[Tally], control: &[Tally]) -> Option<Reduction> {
    if vaccine.len() < 2 || control.len() < 2 {
        return None;
    }
    let sides = [vaccine, control].map(|side| {
        let rates: Vec<f64> = side.iter().map(|t| t.rate()).collect();
        let middle = mean(&rates);
        (middle, variance(&rates) / rates.len() as f64 / middle.powi(2))
    });
    let error = (sides[0].1 + sides[1].1).sqrt();
    (sides[0].0 > 0.0 && sides[1].0 > 0.0 && error > 0.0).then(|| from_log_ratio((sides[0].0 / sides[1].0).ln(), error, (vaccine.len() + control.len() - 2) as f64))
}

/// Compares two groups that live in the same communities. Whatever made a community unlucky did it to both of them, so
/// each is set against its own neighbours before the communities are put together.
pub fn within_community(one: &[Tally], other: &[Tally]) -> Option<Reduction> {
    if one.len() != other.len() || one.len() < 2 {
        return None;
    }
    let rates = [one, other].map(|side| side.iter().map(|t| t.rate()).collect::<Vec<_>>());
    let middles = [mean(&rates[0]), mean(&rates[1])];
    if middles[0] <= 0.0 || middles[1] <= 0.0 {
        return None;
    }
    let apart: Vec<f64> = rates[0].iter().zip(&rates[1]).map(|(a, b)| a / middles[0] - b / middles[1]).collect();
    let error = (variance(&apart) / apart.len() as f64).sqrt();
    (error > 0.0).then(|| from_log_ratio((middles[0] / middles[1]).ln(), error, one.len() as f64 - 1.0))
}

/// The way for a trial that draws lots for each person. Used on a trial of communities, it sees far more evidence than
/// there is.
pub fn by_person(vaccine: Tally, control: Tally) -> Option<Reduction> {
    if vaccine.cases == 0 || control.cases == 0 {
        return None;
    }
    let error = [vaccine, control].iter().map(|t| 1.0 / f64::from(t.cases) - 1.0 / f64::from(t.people)).sum::<f64>().sqrt();
    (error > 0.0).then(|| from_log_ratio((vaccine.rate() / control.rate()).ln(), error, 1e6))
}

/// How alike people in one community are, from 0 (no more than strangers) to 1 (all ill or all well). This is the
/// intracluster correlation, by the analysis of variance method.
pub fn likeness(communities: &[Tally]) -> f64 {
    let groups = communities.len() as f64;
    let people: f64 = communities.iter().map(|t| f64::from(t.people)).sum();
    let all = communities.iter().fold(Tally::default(), |a, &b| a + b).rate();
    let between = communities.iter().map(|t| f64::from(t.people) * (t.rate() - all).powi(2)).sum::<f64>() / (groups - 1.0);
    let within = communities.iter().map(|t| f64::from(t.people) * t.rate() * (1.0 - t.rate())).sum::<f64>() / (people - groups);
    let size = (people - communities.iter().map(|t| f64::from(t.people).powi(2)).sum::<f64>() / people) / (groups - 1.0);
    if between + (size - 1.0) * within <= 0.0 {
        return 0.0;
    }
    ((between - within) / (between + (size - 1.0) * within)).max(0.0)
}

/// How many times more people a trial of communities needs than one that draws lots for each person.
pub fn design_effect(likeness: f64, size: f64) -> f64 {
    1.0 + (size - 1.0) * likeness
}

/// The communities needed on each side to have an 80% chance of finding this difference (Hayes and Bennett, 1999).
/// `spread` is the standard deviation of the risk between communities, divided by the risk.
pub fn communities_needed(control: f64, vaccine: f64, size: f64, spread: f64) -> f64 {
    let chance = control * (1.0 - control) / size + vaccine * (1.0 - vaccine) / size;
    1.0 + (1.96_f64 + 0.8416).powi(2) * (chance + spread.powi(2) * (control.powi(2) + vaccine.powi(2))) / (control - vaccine).powi(2)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn near(got: f64, wanted: f64, within: f64) {
        assert!((got - wanted).abs() <= within, "{got} is not {wanted}");
    }

    #[test]
    fn t_matches_printed_tables() {
        near(t_95(1.0), 12.706, 0.001);
        near(t_95(10.0), 2.228, 0.001);
        near(t_95(1e6), 1.960, 0.001);
        near(t_test(2.5, 18.0), 0.0223, 0.0001);
        near(t_test(0.0, 5.0), 1.0, 1e-12);
        near(t_test(-2.5, 18.0), t_test(2.5, 18.0), 1e-12);
    }

    #[test]
    fn a_trial_worked_out_by_hand() {
        let tally = |cases| Tally { cases, people: 100 };
        // Rates .10 .20 .30 against .40 .50 .60: averages .2 and .5, and a variance of .01 on both sides.
        let r = by_community(&[tally(10), tally(20), tally(30)], &[tally(40), tally(50), tally(60)]).unwrap();
        near(r.estimate, 0.6, 1e-12);
        let error = (0.01_f64 / 3.0 / 0.04 + 0.01 / 3.0 / 0.25).sqrt();
        near(r.low, 1.0 - 0.4 * (2.7764 * error).exp(), 1e-4);
        near(r.p, t_test(0.4_f64.ln() / error, 4.0), 1e-12);
        assert!(by_community(&[tally(1)], &[tally(2), tally(3)]).is_none());
        assert!(by_community(&[tally(0), tally(0)], &[tally(2), tally(3)]).is_none());

        // Rates that rise and fall together are strong evidence, though they differ from place to place.
        let pairs = within_community(&[tally(10), tally(20), tally(31)], &[tally(20), tally(40), tally(60)]).unwrap();
        near(pairs.estimate, 1.0 - 61.0 / 120.0, 1e-12);
        assert!(pairs.p < 0.002 && pairs.low > 0.4, "{pairs:?}");
        assert!(within_community(&[tally(1)], &[tally(2)]).is_none());

        let person = by_person(Tally { cases: 20, people: 1000 }, Tally { cases: 50, people: 1000 }).unwrap();
        near(person.estimate, 0.6, 1e-12);
        near(person.low, 0.3332, 0.0001);
        near(person.high, 0.7601, 0.0001);
        assert!(by_person(Tally { cases: 0, people: 10 }, Tally { cases: 5, people: 10 }).is_none());
    }

    #[test]
    fn likeness_at_its_ends() {
        let all_or_none: Vec<Tally> = (0..10).map(|i| Tally { cases: if i % 2 == 0 { 50 } else { 0 }, people: 50 }).collect();
        near(likeness(&all_or_none), 1.0, 1e-9);
        assert!(likeness(&[Tally { cases: 25, people: 50 }; 10]).abs() < 1e-12);
        near(design_effect(0.05, 101.0), 6.0, 1e-12);
    }

    #[test]
    fn size_of_a_published_example() {
        // With no spread between communities this is the ordinary formula for two proportions, and one more.
        near(communities_needed(0.2, 0.1, 100.0, 0.0), 1.0 + 7.849 * (0.0016 + 0.0009) / 0.01, 0.001);
        assert!(communities_needed(0.2, 0.1, 100.0, 0.25) > 1.8 * communities_needed(0.2, 0.1, 100.0, 0.0));
    }
}
