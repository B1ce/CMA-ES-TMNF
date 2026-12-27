# CMA-ES for TMInterface

Version 1.0. Optimises a run like the built-in bruteforce, but learns which changes help. It switches between fine-tuning (small changes of a few ticks) and CMA-ES (the whole steering line, or a part of it, at once).

## Start
1. Settings > Bruteforce: choose **CMA-ES** in the list at the top (instead of "Bruteforce (built-in)").
2. Set the target and the time frame (below).
3. Editors > Edit a Replay > choose the replay > Launch > **CMA-ES**.
4. Escape stops it. The best inputs are in `Scripts/cmaes.txt`, saved about once per second while it improves, and when you stop. The next search overwrites this file.

To go on from a result, load the file, drive it, save the replay and start from that one.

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

## Settings
- **Target:** finish time, checkpoint time, trigger (time and/or speed) or single point (distance and/or speed). For the most speed at 5.00 s: single point, weight of speed 100 %, measure from 4.99 until 5.00.
- **Change inputs from / until:** as in bruteforce. Keep it to one section of the track; long or chaotic parts rarely reach the target.
- **Time between steering points:** fewer points learn faster, more points allow finer steering.
- **Steering change at the start:** how far the first CMA-ES attempts go. It adapts by itself afterwards.
- **Gas and brake change:** also moves presses and releases. 0 = off.
- **Method:** both (default), only CMA-ES, or only fine-tuning.
- **Attempts per generation:** 0 = automatic. Only for CMA-ES.

When a round hardly gets better, a new one starts around the best run by itself.

After the plugin file changes, choose CMA-ES in the list again: TMInterface goes back to "Bruteforce (built-in)".
