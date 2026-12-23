# outbreak-sim

What does a vaccine do for the people who didn't get it? This simulates outbreaks in many communities at once, runs a trial that vaccinates half of the *communities* rather than half of the people, and shows what that kind of trial can see and what it costs. Rust with no libraries.

It grew out of a statistics assignment at KCA University on trials that vaccinate whole communities: why anyone would run one, when drawing lots for each person is simpler and needs fewer people. The answer is easier to see than to read. The disease and the vaccine are made up.

## Try it

You need Rust 1.85 or later.

```bash
cargo run --release -- compare
```

```text
40 communities of 500 people, half of them vaccinated. 70% of people agree to take part.

Average of 1000 trials                          fewer cases

Lots drawn for communities
  vaccinated, against their own neighbours           47%
  not vaccinated, but their neighbours are           64%
  vaccinated, against the other communities          81%
  everyone, against the other communities            76%

Lots drawn for each person
  vaccinated, against their own neighbours           43%
  what it does for everyone else                  can't say
```

Both trials test the same vaccine on the same people. The usual one reports 43%. Give the vaccine to 7 in 10 people of a whole community, and it has 76% fewer cases, because the outbreak runs out of people to infect. Even those who said no are 64% better off, and a trial that mixes vaccinated and unvaccinated neighbours has no way to notice.

## The five commands

- **`trial`** runs one trial of each kind and analyses it as a statistician would, with 95% intervals and p-values.
- **`compare`** averages many, as above.
- **`power`** shows how many communities it takes, and the mistake to avoid.
- **`coverage`** shows how many have to be vaccinated before the rest are safe too.
- **`visits`** shows what happens when people from different communities mix.

Every setting of the disease, the vaccine and the trial can be changed. `cargo run --release` lists them.

## Neighbours are not separate evidence

```text
                Finds a vaccine      Finds one that does nothing
communities     that works           counting         counting
on each side    (overall effect)     communities      people
3               36%                  4%               82%
5               70%                  2%               86%
8               97%                  2%               88%
12              100%                 2%               86%
```

The last column is a vaccine that does nothing at all, tested with 500 people in each community and analysed as if every person were separate evidence. It is "proved" to work, or to do harm, 86% of the time. People in one community catch the disease from each other, so they fall ill together or not at all, and 500 of them can tell you as much as 14 strangers would. The right analysis counts each community once.

## How many is enough

![Cases among everyone, the vaccinated and the rest, as more of a community is vaccinated. All three fall together, and theory puts the point where the outbreak can't take hold at 83%](docs/coverage.svg)

With an r0 of 2, half the people have to be immune. This vaccine stops 60% of infections, so it takes 83% of people. The curves bend towards that point and don't snap to zero there, because a community of 500 still has the cases that came in from outside.

## When communities mix

![The number of cases prevented, as more contacts are with people from any community. Protection for those who are not vaccinated falls to nothing](docs/visits.svg)

If people from vaccinated villages work and shop in the others, the two sides grow alike, and the trial makes a good vaccine look worse. A tenth of contacts is enough to cut the protection it finds for the unvaccinated from 64% to 35%. Real trials leave a gap between communities for this reason.

## The model

People are susceptible, then infected, then infectious, then immune, one day at a time. Everyone in a group runs the same risk on the same day, so the program counts people and draws from a binomial distribution instead of following each one. That makes a trial of 20,000 people take about a millisecond, and `power` can run 14,000 of them in a few seconds.

## How it is checked

```bash
cargo test
```

- One large outbreak ends at the size given by the final size equation, for three values of r0, with and without immunity.
- No outbreak takes hold above the threshold, and one does below it.
- Direct and indirect effects multiply to the total effect, as Halloran and Struchiner showed they must.
- With a useless vaccine, the right analysis is wrong less than 7% of the time in 1,000 trials, and the naive one more than 60%.
- The statistics against printed tables and a small trial worked out by hand.

## Not covered

- No households, schools or ages. Everyone in a community meets everyone else equally.
- People who refuse the vaccine are like everyone else here. In life they may differ, and comparing them with the vaccinated is then unfair.
- It is for learning how such trials behave, and not for planning a real one or for any decision about health.
