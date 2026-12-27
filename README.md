# CMA-ES 1.0

A TMInterface plugin that optimises runs. You use it like the built-in bruteforce, but it learns while it searches which changes make the run better.

## How it works

It switches between two methods by itself:

- **Fine-tuning** tries small changes of a few ticks, often a single tick, on top of the best run. It learns which kind and size of change helps. When it gets stuck, it may let the run become slightly worse for a while to find a way out.
- **CMA-ES** changes the whole steering line, or a part of it, at once and learns which changes work together.

Fine-tuning starts each attempt from a saved state right before the first change, so no time is lost on the part that stays the same.

## Features

- Four targets: finish time, checkpoint time, trigger (time and/or speed) and single point (distance and/or speed)
- Precise times, so improvements smaller than 0.01 s count
- Can also move gas and brake presses
- Starts a new round around the best run when it stops getting better
- Saves the best inputs about once per second while it improves, and when you stop

## Installation

Copy `CMAES.as` into `Documents/TMInterface/Plugins`.

Tested with TMInterface 2.2.2.

## How to use

1. Open Settings > Bruteforce and choose **CMA-ES** in the list at the top.
2. Set the target and the time frame in which inputs may change.
3. Go to Editors > Edit a Replay, choose a replay, then Launch > **CMA-ES**.
4. Press Escape to stop. The best inputs are in `Scripts/cmaes.txt`. The next search overwrites this file.

## Best settings

These worked best in the tests on A01 and A07, starting from runs that were already good. All except the time frame and the target are the defaults.

| Setting | Value | Why |
|---|---|---|
| Method | CMA-ES and fine-tuning | Best choice overall: fine-tuning gains quickly, CMA-ES helps when it gets stuck |
| Time frame | 2.5 to 6 s | The length used in the tests. End it at the target (0 = until the target) |
| Time between steering points | 0.10 s | Used in all tests of this version, gives 25 to 60 points for these time frames |
| Steering change at the start | 1000 | With 3000, every attempt missed the target on a good run (tested with an early version) |
| Gas and brake change | 0 ms, or 20 to 30 ms | Use 20 to 30 ms if there are gas or brake presses in the time frame that may move |
| Attempts per generation | 0 (automatic) | |
| Search time | 20 s to 2 min per section | For speed almost all of the gain came in the first 20 s. For the finish time, 100 s gained more than twice as much |

For the most speed at a certain time, for example 5.00 s: target Single point, weight of speed 100%, measure from 4.99 until 5.00.

Results differ from run to run, so starting the same search two or three times can pay off. Copy `cmaes.txt` first, because the next search overwrites it.

Not tested: a larger steering change (3000 to 8000) to look for a completely different line, and replays driven with keyboard steering.

## Benchmark

A01-Race, starting from an already optimised TAS replay. The table shows the median result, with the best one in brackets.

**20 seconds, 9 runs each**

| Target | Replay | Built-in bruteforce | CMA-ES |
|---|---|---|---|
| Speed at 5.00 s (km/h) | 210.504 | 210.802 (210.840) | **210.886** (210.889) |
| Speed at 6.60 s (km/h) | 242.078 | 245.062 (245.132) | **245.192** (245.252) |
| Finish time (s) | 23.489565 | 23.489507 (23.489315) | **23.489486** (23.489396) |

**100 seconds, 3 runs each**

| Target | Replay | Built-in bruteforce | CMA-ES |
|---|---|---|---|
| Speed at 6.60 s (km/h) | 242.078 | 245.172 (245.177) | **245.256** (245.257) |
| Finish time (s) | 23.489565 | 23.489492 (23.489322) | **23.489354** (23.489351) |

Inputs could change from 1.00 s for the speed targets and from 18.00 s for the finish. Bruteforce used one group of settings: up to 3 changed inputs, steering up to 10153, time up to 10 ms, and steering filled in for every tick. Other settings may do better.

Both searches are random. The finish is close: CMA-ES has the better median, but the single best finish came from bruteforce.

## Good to know

- Work on one section at a time. In long or chaotic sections most attempts miss the target.
