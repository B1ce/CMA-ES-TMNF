# CMA-ES 1.0

A TMInterface plugin that optimises runs with CMA-ES. You use it like the built-in bruteforce, but it changes the whole steering line at once and learns which changes work together.

## Features

- Four targets: finish time, checkpoint time, trigger (time and/or speed) and single point (distance and/or speed)
- Precise times, so improvements smaller than 0.01 s count
- Can also move gas and brake presses
- Starts a new round around the best run when it stops getting better
- Saves the best inputs at every improvement

## Installation

Copy `CMAES.as` into `Documents/TMInterface/Plugins`.

Tested with TMInterface 2.2.2.

## How to use

1. Open Settings > Bruteforce and choose **CMA-ES** in the list at the top.
2. Set the target and the time frame in which inputs may change.
3. Go to Editors > Edit a Replay, choose a replay, then Launch > **CMA-ES**.
4. Press Escape to stop. The best inputs are in `Scripts/cmaes.txt`. The next search overwrites this file.

## Benchmark

Highest speed on the start of A01-Race, starting from an already optimised TAS replay. Inputs could change from 1.00 s until 0.10 s before the measured time.

| Speed at | Search time | Replay | Built-in bruteforce | CMA-ES |
|---|---|---|---|---|
| 5.00 s | 10 s | 210.504 km/h | **210.864 km/h** | 210.811 to 210.830 km/h |
| 6.60 s | about 20 s | 242.078 km/h | **245.140 km/h** | 244.711 to 245.087 km/h |

Bruteforce ran once per row with one group of settings. CMA-ES ran once with each of several settings (8 and 5), so its column shows the range. Both searches are random, so other runs will give slightly different numbers.

In these short tests CMA-ES came close to bruteforce but did not beat it. It makes smooth steering changes, while bruteforce also finds jagged changes of a single tick. Longer searches were not compared.

## Good to know

- Work on one section at a time. In long or chaotic sections most attempts miss the target.
- 20 to 40 steering points in the time frame are a good start.
- Use a small steering change (100 to 1000) for a run that is already good, and a large one (3000 to 8000) to look for another line.
