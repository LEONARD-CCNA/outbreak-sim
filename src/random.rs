//! Random numbers. A seed gives the same numbers on every machine.

/// A small, fast generator (`SplitMix64`).
#[derive(Clone)]
pub struct Rng {
    state: u64,
}

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    /// A generator of its own for the `number`th of many runs, so that runs can be shared out over threads.
    pub fn for_run(seed: u64, number: u64) -> Self {
        let mut mixer = Self::new(seed ^ number.wrapping_mul(0xd1b5_4a32_d192_ed03));
        Self::new(mixer.next())
    }

    fn next(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// A number from 0 up to, but not including, 1.
    pub fn uniform(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// A draw from the normal curve (Box and Muller).
    pub fn normal(&mut self) -> f64 {
        (-2.0 * (1.0 - self.uniform()).ln()).sqrt() * (std::f64::consts::TAU * self.uniform()).cos()
    }

    /// How many of `n` people something happens to, when each has the chance `p`. This is exact, not an approximation:
    /// it walks up the binomial distribution from 0. A large group is split so that the first step can't round to 0.
    pub fn binomial(&mut self, n: u32, p: f64) -> u32 {
        if n == 0 || p <= 0.0 {
            return 0;
        }
        if p >= 1.0 {
            return n;
        }
        if p > 0.5 {
            return n - self.binomial(n, 1.0 - p);
        }
        if f64::from(n) * p > 300.0 {
            let half = n / 2;
            return self.binomial(half, p) + self.binomial(n - half, p);
        }
        let odds = p / (1.0 - p);
        let mut chance = (f64::from(n) * (-p).ln_1p()).exp();
        let mut left = self.uniform();
        let mut count = 0;
        while left >= chance && count < n {
            left -= chance;
            count += 1;
            chance *= odds * f64::from(n - count + 1) / f64::from(count);
        }
        count
    }

    pub fn shuffle<T>(&mut self, items: &mut [T]) {
        for last in (1..items.len()).rev() {
            let other = (self.uniform() * (last + 1) as f64) as usize;
            items.swap(last, other);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Rng;

    #[test]
    fn binomial_has_the_right_average_and_spread() {
        let mut rng = Rng::new(1);
        for (n, p) in [(1, 0.3), (20, 0.04), (500, 0.5), (900, 0.93), (20_000, 0.2)] {
            let draws: Vec<f64> = (0..40_000).map(|_| f64::from(rng.binomial(n, p))).collect();
            let mean = draws.iter().sum::<f64>() / 40_000.0;
            let spread = draws.iter().map(|d| (d - mean).powi(2)).sum::<f64>() / 40_000.0;
            let wanted = f64::from(n) * p;
            assert!((mean - wanted).abs() < 4.0 * (wanted * (1.0 - p) / 40_000.0).sqrt(), "{n} {p}: {mean}");
            assert!((spread / (wanted * (1.0 - p)) - 1.0).abs() < 0.04, "{n} {p}: {spread}");
        }
        assert_eq!((0, 7, 0), (rng.binomial(9, 0.0), rng.binomial(7, 1.0), rng.binomial(0, 0.5)));
    }

    #[test]
    fn binomial_matches_every_chance_for_a_small_group() {
        let mut rng = Rng::new(2);
        let mut seen = [0.0_f64; 5];
        for _ in 0..200_000 {
            seen[rng.binomial(4, 0.3) as usize] += 1.0 / 200_000.0;
        }
        for (got, wanted) in seen.iter().zip([0.2401, 0.4116, 0.2646, 0.0756, 0.0081]) {
            assert!((got - wanted).abs() < 0.004, "{got} {wanted}");
        }
    }

    #[test]
    fn normal_and_shuffle() {
        let mut rng = Rng::new(3);
        let draws: Vec<f64> = (0..100_000).map(|_| rng.normal()).collect();
        let within = draws.iter().filter(|d| d.abs() < 1.96).count() as f64 / 100_000.0;
        assert!((within - 0.95).abs() < 0.003, "{within}");
        let mut first = [0; 4];
        for _ in 0..40_000 {
            let mut cards = [0, 1, 2, 3];
            rng.shuffle(&mut cards);
            first[cards[0]] += 1;
        }
        assert!(first.iter().all(|&n| (9_600..10_400).contains(&n)), "{first:?}");
    }
}
