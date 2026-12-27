// CMA-ES for TMInterface
//
// Works like the built-in bruteforce: pick "CMA-ES" as the behavior in the
// validation settings, then validate a replay. Bruteforce changes a few inputs
// at random. This has two ways to look for a better run and switches between them:
//
//   Fine-tuning: small changes of a few ticks, often of a single tick, on top of
//   the best run. It learns which kind, length and size of change helps, and
//   starts each attempt from a saved state right before the first change. When it
//   is stuck it may look around: the run is allowed to become slightly worse for a while.
//
//   Line (CMA-ES): changes the whole steering line at once. Steering points are
//   spread over the time frame or a part of it, and CMA-ES learns from every group
//   of attempts which points have to move together, and how far. This finds
//   changes that only help when many inputs change at the same time.
//
// How one search goes:
//   1. The replay is driven once, up to the target (base run).
//   2. The first round is fine-tuning.
//   3. When a round hardly gets better, the next one starts from the best run:
//      a new line, or looking around with fine-tuning.
//   4. Before every round the best run is driven from the start, as a check.

PluginInfo@ GetPluginInfo()
{
    PluginInfo info;
    info.Name = "CMA-ES";
    info.Author = "Richard & Claude";
    info.Version = "1.0";
    info.Description = "Optimises runs with CMA-ES: changes the whole steering line at once and learns what works";
    return info;
}

const string ID = "cmaes";
const int FULL_STEER = 65536;
const int EVENT_ZERO = 100010;      // event time of race time 0
const int GIVE_UP_AFTER = 100;      // ms an attempt may be later than the best run
const int MAX_STATES = 100;         // saved places along the best run
const int MAX_POINTS = 150;
const double FAILED = 1000000.0;    // score of an attempt that misses the target

void Main()
{
    RegisterVariable("cmaes_target", "finish");
    RegisterVariable("cmaes_target_cp", 1);
    RegisterVariable("cmaes_target_trigger", 1);
    RegisterVariable("cmaes_target_point", "0 0 0");
    RegisterVariable("cmaes_weight", 0);
    RegisterVariable("cmaes_eval_min_time", 0);
    RegisterVariable("cmaes_eval_max_time", 0);
    RegisterVariable("cmaes_condition_speed", 0);
    RegisterVariable("cmaes_keep_all_cps", true);
    RegisterVariable("cmaes_inputs_min_time", 0);
    RegisterVariable("cmaes_inputs_max_time", 0);
    RegisterVariable("cmaes_point_spacing", 100);
    RegisterVariable("cmaes_steer_spread", 1000);
    RegisterVariable("cmaes_pedal_spread", 0);
    RegisterVariable("cmaes_population", 0);
    RegisterVariable("cmaes_mode", "both");
    RegisterVariable("cmaes_result_filename", "cmaes.txt");
    RegisterValidationHandler(ID, "CMA-ES", RenderSettings);
}

// ---------------------------------------------------------------- Numbers

double Root(double v)
{
    if (v <= 0) return 0;
    double r = Math::Sqrt(float(v));
    if (r <= 0) return 0;
    return 0.5 * (r + v / r);       // Math::Sqrt only has float accuracy
}

class Random
{
    uint64 s = 1;
    bool hasSpare = false;
    double spare = 0;

    void Seed(uint64 seed)
    {
        s = seed * 2685821657736338717 + 88172645463325252;
        if (s == 0) s = 1;
        hasSpare = false;
        for (int i = 0; i < 20; i++) Next();
    }

    uint64 Next()
    {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        return s;
    }

    // 0 <= result < 1
    double Uniform()
    {
        return double(int64(Next() >> 12)) / 4503599627370496.0;
    }

    double Normal()
    {
        if (hasSpare) { hasSpare = false; return spare; }
        double a, b, r;
        do
        {
            a = 2 * Uniform() - 1;
            b = 2 * Uniform() - 1;
            r = a * a + b * b;
        } while (r >= 1 || r < 1e-12);
        double f = Root(-2.0 * Math::Log(float(r)) / r);
        spare = b * f;
        hasSpare = true;
        return a * f;
    }
}

Random rng;

// CMA-ES (Hansen), with a Cholesky factor in place of the eigenvectors.
// Lower scores are better, only their order counts.
class Cma
{
    int n = 0;
    int lambda = 0;
    int mu = 0;
    double sigma = 1;
    int generation = 0;
    array<double> weights;
    array<double> mean;
    array<double> C;        // n x n, lower half is used
    array<double> A;        // C = A * A'
    array<double> pathS;
    array<double> pathC;
    array<double> z;        // lambda x n
    array<double> y;        // lambda x n
    double muEff, cs, ds, cc, c1, cmu, chiN;
    int lastFactor = 0;
    int factorEvery = 1;

    void Start(int dims, int population, double startSigma)
    {
        n = dims;
        lambda = population;
        mu = lambda / 2;
        sigma = startSigma;
        generation = 0;
        lastFactor = 0;

        weights.Resize(mu);
        double sum = 0;
        for (int i = 0; i < mu; i++)
        {
            weights[i] = Math::Log((lambda + 1) / 2.0f) - Math::Log(float(i + 1));
            sum += weights[i];
        }
        double squares = 0;
        for (int i = 0; i < mu; i++)
        {
            weights[i] = weights[i] / sum;
            squares += weights[i] * weights[i];
        }
        muEff = 1 / squares;

        double N = n;
        cs = (muEff + 2) / (N + muEff + 5);
        ds = 1 + cs;
        double extra = Root((muEff - 1) / (N + 1)) - 1;
        if (extra > 0) ds += 2 * extra;
        cc = (4 + muEff / N) / (N + 4 + 2 * muEff / N);
        c1 = 2 / ((N + 1.3) * (N + 1.3) + muEff);
        cmu = 2 * (muEff - 2 + 1 / muEff) / ((N + 2) * (N + 2) + muEff);
        if (cmu > 1 - c1) cmu = 1 - c1;
        chiN = Root(N) * (1 - 1 / (4 * N) + 1 / (21 * N * N));
        factorEvery = int(1 / (c1 + cmu) / N / 10);
        if (factorEvery < 1) factorEvery = 1;

        mean.Resize(n);
        pathS.Resize(n);
        pathC.Resize(n);
        C.Resize(n * n);
        A.Resize(n * n);
        z.Resize(lambda * n);
        y.Resize(lambda * n);
        for (int i = 0; i < n; i++)
        {
            mean[i] = 0;
            pathS[i] = 0;
            pathC[i] = 0;
            for (int j = 0; j < n; j++)
            {
                C[i * n + j] = i == j ? 1 : 0;
                A[i * n + j] = i == j ? 1 : 0;
            }
        }
    }

    // Draws attempt k of this generation
    void Ask(int k, array<double>& x)
    {
        int row = k * n;
        for (int i = 0; i < n; i++) z[row + i] = rng.Normal();
        for (int i = 0; i < n; i++)
        {
            double sum = 0;
            int a = i * n;
            for (int j = 0; j <= i; j++) sum += A[a + j] * z[row + j];
            y[row + i] = sum;
            x[i] = mean[i] + sigma * sum;
        }
    }

    void Tell(const array<double>& scores)
    {
        generation++;
        array<int> order(lambda);
        for (int i = 0; i < lambda; i++)
        {
            int at = i;
            while (at > 0 && scores[order[at - 1]] > scores[i]) { order[at] = order[at - 1]; at--; }
            order[at] = i;
        }

        double csRoot = Root(cs * (2 - cs) * muEff);
        double length = 0;
        array<double> step(n);
        for (int i = 0; i < n; i++)
        {
            double zw = 0;
            double yw = 0;
            for (int k = 0; k < mu; k++)
            {
                zw += weights[k] * z[order[k] * n + i];
                yw += weights[k] * y[order[k] * n + i];
            }
            step[i] = yw;
            mean[i] = mean[i] + sigma * yw;
            pathS[i] = (1 - cs) * pathS[i] + csRoot * zw;
            length += pathS[i] * pathS[i];
        }
        length = Root(length);

        double settle = 1 - Math::Pow(float(1 - cs), 2.0f * generation);
        bool still = length / Root(settle) / chiN < 1.4 + 2.0 / (n + 1);
        double ccRoot = still ? Root(cc * (2 - cc) * muEff) : 0;
        for (int i = 0; i < n; i++) pathC[i] = (1 - cc) * pathC[i] + ccRoot * step[i];

        double keep = 1 - c1 - cmu + (still ? 0 : c1 * cc * (2 - cc));
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j <= i; j++)
            {
                double sum = 0;
                for (int k = 0; k < mu; k++)
                {
                    int row = order[k] * n;
                    sum += weights[k] * y[row + i] * y[row + j];
                }
                C[i * n + j] = keep * C[i * n + j] + c1 * pathC[i] * pathC[j] + cmu * sum;
            }
        }

        double change = cs / ds * (length / chiN - 1);
        if (change > 1) change = 1;
        sigma *= Math::Exp(float(change));

        if (generation - lastFactor >= factorEvery) Factor();
    }

    void Factor()
    {
        lastFactor = generation;
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j <= i; j++)
            {
                double sum = C[i * n + j];
                for (int k = 0; k < j; k++) sum -= A[i * n + k] * A[j * n + k];
                if (i == j)
                {
                    double least = 1e-10 * C[i * n + i] + 1e-30;
                    A[i * n + i] = Root(sum > least ? sum : least);
                }
                else A[i * n + j] = sum / A[j * n + j];
            }
        }
    }

    // How far coordinate i is spread at the moment
    double Spread(int i) { return sigma * Root(C[i * n + i]); }

    void KeepSpread(int i, double least)
    {
        if (Spread(i) < least) C[i * n + i] = (least / sigma) * (least / sigma);
    }
}

// --------------------------------------------------------------- Settings

enum Target { Finish, Checkpoint, Trigger, Point }
const array<string> TARGET_IDS = { "finish", "checkpoint", "trigger", "point" };
const array<string> TARGET_NAMES = { "Finish time", "Checkpoint time", "Trigger", "Single point" };

const array<string> MODE_IDS = { "both", "line", "fine" };
const array<string> MODE_NAMES = { "CMA-ES and fine-tuning", "Only CMA-ES", "Only fine-tuning" };

Target GetTarget()
{
    int i = TARGET_IDS.Find(GetVariableString("cmaes_target"));
    return i < 0 ? Target::Finish : Target(i);
}

int WholeTicks(double ms) { return int(ms / 10 + 0.5) * 10; }

void Hint(const string&in text)
{
    if (UI::IsItemHovered() && UI::BeginTooltip())
    {
        UI::Text(text);
        UI::EndTooltip();
    }
}

void RenderSettings()
{
    if (UI::CollapsingHeader("What to improve"))
    {
        Target target = GetTarget();
        if (UI::BeginCombo("Target", TARGET_NAMES[target]))
        {
            for (uint i = 0; i < TARGET_IDS.Length; i++)
                if (UI::Selectable(TARGET_NAMES[i], int(i) == int(target))) SetVariable("cmaes_target", TARGET_IDS[i]);
            UI::EndCombo();
        }

        if (target == Target::Checkpoint)
        {
            if (UI::InputIntVar("Checkpoint number", "cmaes_target_cp") < 1) SetVariable("cmaes_target_cp", 1);
        }
        else if (target == Target::Trigger) RenderTriggerChoice();
        else if (target == Target::Point)
        {
            UI::DragFloat3Var("Point", "cmaes_target_point");
            if (UI::Button("Copy from camera"))
            {
                auto camera = GetCurrentCamera();
                if (camera !is null) SetPoint(camera.Location.Position);
            }
            UI::SameLine();
            if (UI::Button("Copy from car"))
            {
                auto sim = GetSimulationManager();
                if (sim !is null && sim.InRace) SetPoint(sim.Dyna.CurrentState.Location.Position);
            }
            UI::InputTimeVar("Measure from", "cmaes_eval_min_time");
            UI::InputTimeVar("Measure until", "cmaes_eval_max_time");
            Hint("0 = until the end of the run.\nAn earlier time makes every attempt shorter, so there are more of them.");
        }

        if (target == Target::Trigger || target == Target::Point)
        {
            UI::SliderFloatVar("Weight of speed", "cmaes_weight", 0, 100, "%.1f%%");
            Hint(target == Target::Trigger
                ? "0% = only the time at the trigger, 100% = only the speed there.\nAt 50%, 10 ms count as much as 1 km/h."
                : "0% = only the distance to the point, 100% = only the speed.\nAt 50%, 1 m counts as much as 1 km/h.");
        }

        if (UI::InputFloatVar("Lowest speed (km/h)", "cmaes_condition_speed") < 0) SetVariable("cmaes_condition_speed", 0);
        Hint("Attempts that are slower than this at the target do not count. 0 = off.");
        if (target == Target::Trigger || target == Target::Point)
        {
            UI::CheckboxVar("Keep all checkpoints", "cmaes_keep_all_cps");
            Hint("Attempts need at least as many checkpoints as the base run at the target.");
        }
    }

    if (UI::CollapsingHeader("What may change"))
    {
        UI::InputTimeVar("Change inputs from", "cmaes_inputs_min_time");
        UI::InputTimeVar("Change inputs until", "cmaes_inputs_max_time");
        Hint("0 = until the target.");
        if (UI::Button("Copy times from Bruteforce"))
        {
            SetVariable("cmaes_inputs_min_time", GetVariableDouble("bf_inputs_min_time"));
            SetVariable("cmaes_inputs_max_time", GetVariableDouble("bf_inputs_max_time"));
            SetVariable("cmaes_eval_min_time", GetVariableDouble("bf_eval_min_time"));
            SetVariable("cmaes_eval_max_time", GetVariableDouble("bf_eval_max_time"));
        }

        int spacing = UI::InputTimeVar("Time between steering points", "cmaes_point_spacing", 10);
        if (spacing < 10) SetVariable("cmaes_point_spacing", 10);
        int length = int(GetVariableDouble("cmaes_inputs_max_time") - GetVariableDouble("cmaes_inputs_min_time"));
        Hint("The change of steering is a line through these points.\n"
            "Fewer points learn faster, more points allow finer steering.\n"
            "Good to start with: 20 to 40 points.");
        if (length > 0) UI::TextDimmed("= " + PointCount(length / 10 + 1, Math::Max(1, spacing / 10), 0) + " steering points");

        UI::SliderIntVar("Steering change at the start", "cmaes_steer_spread", 10, 20000);
        Hint("Typical change of a steering point in the first attempts (65536 = full steering).\n"
            "CMA-ES adapts this by itself afterwards. Small (100 to 1000) for a run that is\n"
            "already good, large (3000 to 8000) to look for another line.\n"
            "If no attempt reaches the target, the search takes a quarter of it by itself.");
        UI::SliderIntVar("Gas and brake change (ms)", "cmaes_pedal_spread", 0, 200);
        Hint("Also moves gas and brake presses and releases in the time frame.\n0 = they stay where they are.");
    }

    if (UI::CollapsingHeader("Search"))
    {
        string mode = GetVariableString("cmaes_mode");
        int chosen = Math::Max(0, MODE_IDS.Find(mode));
        if (UI::BeginCombo("Method", MODE_NAMES[chosen]))
        {
            for (uint i = 0; i < MODE_IDS.Length; i++)
                if (UI::Selectable(MODE_NAMES[i], int(i) == chosen)) SetVariable("cmaes_mode", MODE_IDS[i]);
            UI::EndCombo();
        }
        Hint("CMA-ES finds the line, fine-tuning then tries small changes of a few ticks on top of it.");
        if (UI::InputIntVar("Attempts per generation", "cmaes_population") < 0) SetVariable("cmaes_population", 0);
        Hint("0 = automatic (about 10 to 20). More is slower but gets stuck less often.\n"
            "It doubles by itself, up to 8 times, when a restart finds nothing better.");
        UI::InputTextVar("Result file", "cmaes_result_filename");
        Hint("Best inputs so far, saved in the Scripts folder at every improvement.\nIt is overwritten by the next search.");
    }
}

void RenderTriggerChoice()
{
    auto ids = GetTriggerIds();
    if (ids.Length == 0)
    {
        UI::TextWrapped("There are no triggers yet. Add one in the trigger settings.");
        return;
    }
    int chosen = Math::Clamp(int(GetVariableDouble("cmaes_target_trigger")), 1, int(ids.Length));
    if (UI::BeginCombo("Trigger", TriggerName(chosen)))
    {
        for (int i = 1; i <= int(ids.Length); i++)
            if (UI::Selectable(TriggerName(i), i == chosen)) SetVariable("cmaes_target_trigger", i);
        UI::EndCombo();
    }
}

string TriggerName(int number)
{
    vec3 p = GetTriggerByIndex(number - 1).Position;
    return number + ". (" + Fixed(p.x, 1) + ", " + Fixed(p.y, 1) + ", " + Fixed(p.z, 1) + ")";
}

void SetPoint(const vec3&in p)
{
    SetVariable("cmaes_target_point", Fixed(p.x, 3) + " " + Fixed(p.y, 3) + " " + Fixed(p.z, 3));
}

string Fixed(double v, int digits) { return Text::FormatFloat(v, "", 0, digits); }

// ------------------------------------------------------------- One attempt

// Watches one attempt until it reaches the target or misses it
class Attempt
{
    // What to reach
    Target target;
    int checkpoint = 0;
    Trigger3D box;
    vec3 point;
    double weight = 0;
    double minSpeed = 0;
    int measureFrom = 0;
    int measureUntil = 0;
    int neededCps = 0;
    int giveUpAt = 0;
    int saveFrom = 0;               // from here on the state before every tick is kept
    double cutoff = 1e30;           // time to beat, a time that is worse is not measured exactly
    bool strict = false;            // an attempt that can not beat the cutoff ends at once
    vec3 goal;                      // where the base run reached the target
    bool hasGoal = false;

    // How it went
    bool hit = false;
    double score = 0;               // trigger: 10 ms count like 1 km/h
    double time = 0;                // ms
    double speed = 0;               // km/h
    double distance = 0;            // m
    int hitTick = 0;
    int cps = 0;
    vec3 place;

    vec3 lastPosition;
    double lastSpeed = 0;
    bool wasInside = false;
    double closest = 0;
    SimulationState@ before = null;
    bool splitting = false;
    double low = 0;
    double high = 1;
    double part = 0;
    bool again = false;             // needs a second drive, with saveFrom set earlier

    void Begin(SimulationManager@ sim)
    {
        hit = false;
        again = false;
        splitting = false;
        closest = 1e9;
        score = 1e30;
        @before = null;
        lastPosition = sim.Dyna.CurrentState.Location.Position;
        lastSpeed = Kmh(sim);
        wasInside = target == Target::Trigger && Inside(lastPosition);
    }

    double Kmh(SimulationManager@ sim) { return sim.Dyna.CurrentState.LinearSpeed.Length() * 3.6; }

    bool Reached(SimulationManager@ sim)
    {
        if (target == Target::Finish) return sim.PlayerInfo.RaceFinished;
        return int(sim.PlayerInfo.CurCheckpointCount) >= checkpoint;
    }

    // Returns true when the attempt is over
    bool Step(SimulationManager@ sim)
    {
        if (splitting) return Split(sim);

        int now = sim.TickTime;     // RaceTime stands still from the finish on
        if (target == Target::Point && now < measureFrom) return false;
        vec3 position = sim.Dyna.CurrentState.Location.Position;
        double kmh = Kmh(sim);
        bool over = false;

        if (target == Target::Finish || target == Target::Checkpoint)
        {
            if (Reached(sim))
            {
                hitTick = now;
                if (before is null)
                {
                    // Earlier than expected: drive it once more and keep that state
                    again = true;
                    saveFrom = now - 10;
                    return true;
                }
                speed = kmh;
                place = position;
                cps = sim.PlayerInfo.CurCheckpointCount;
                splitting = true;
                low = 0;
                high = 1;
                part = 0.5;
                double toBeat = (cutoff - (now - 10)) / 10;
                if (toBeat <= 0) { if (strict) { hit = false; score = now; return true; } }
                else if (toBeat < 1) part = toBeat;
                TryPart(sim);
                return false;
            }
            if (now >= saveFrom) @before = sim.SaveState();
            if (hasGoal && now >= giveUpAt - 2 * GIVE_UP_AFTER)
                closest = Math::Min(float(closest), Math::Distance(position, goal));
        }
        else if (target == Target::Trigger)
        {
            float from;
            bool inside = Inside(position);
            if (!wasInside && Enters(lastPosition, position, from))
            {
                hitTick = now;
                time = now - 10 + 10 * from;
                speed = lastSpeed + (kmh - lastSpeed) * from;
                place = position;
                cps = sim.PlayerInfo.CurCheckpointCount;
                Judge((1 - weight) * time / 10 - weight * speed);
                return true;
            }
            wasInside = inside;
            closest = Math::Min(float(closest), box.Distance(position));
        }
        else if (now > measureFrom)
        {
            // Closest place on the way since the last tick, and the tick itself:
            // the closest place is not always the fastest one
            vec3 way = position - lastPosition;
            float square = way.LengthSquared();
            float along = square > 0 ? Math::Clamp(Math::Dot(point - lastPosition, way) / square, 0.0f, 1.0f) : 0.0f;
            RatePlace(sim, now, lastPosition + way * along, lastSpeed + (kmh - lastSpeed) * along, along);
            RatePlace(sim, now, position, kmh, 1);
            over = now >= measureUntil;
        }

        lastPosition = position;
        lastSpeed = kmh;
        if (now >= giveUpAt) over = true;
        if (over && !hit) score = FAILED + closest + 1000 * Math::Max(0, neededCps - int(sim.PlayerInfo.CurCheckpointCount));
        return over;
    }

    void RatePlace(SimulationManager@ sim, int now, const vec3&in p, double v, double along)
    {
        double d = Math::Distance(p, point);
        double s = (1 - weight) * d - weight * v;
        int count = sim.PlayerInfo.CurCheckpointCount;
        if (v < minSpeed || count < neededCps || s >= score) return;
        hit = true;
        score = s;
        distance = d;
        speed = v;
        time = now - 10 + 10 * along;
        hitTick = now;
        cps = count;
        place = p;
    }

    void Judge(double value)
    {
        hit = speed >= minSpeed && cps >= neededCps;
        if (hit) score = value;
        else score = FAILED + Math::Max(0.0f, float(minSpeed - speed)) + 1000 * Math::Max(0, neededCps - cps);
    }

    // The game only knows whole ticks. Repeating the last tick with a part of
    // the speed shows after which part of it the line is touched.
    void TryPart(SimulationManager@ sim)
    {
        sim.RewindToState(before, false);
        vec3 a = sim.Dyna.CurrentState.LinearSpeed;
        vec3 b = sim.Dyna.CurrentState.AngularSpeed;
        sim.Dyna.CurrentState.LinearSpeed = a * float(part);
        sim.Dyna.CurrentState.AngularSpeed = b * float(part);
    }

    bool Split(SimulationManager@ sim)
    {
        if (Reached(sim)) high = part;
        else low = part;
        bool slower = hitTick - 10 + 10 * low >= cutoff - 0.00001;
        if (high - low > (slower ? (strict ? 1 : 0.0002) : 0.000002))
        {
            part = 0.5 * (low + high);
            TryPart(sim);
            return false;
        }
        splitting = false;
        time = hitTick - 10 + 10 * high;
        Judge(time);
        return true;
    }

    bool Inside(const vec3&in p) { return box.ContainsPoint(p); }

    // Part of the way from a to b after which the box is entered
    bool Enters(const vec3&in a, const vec3&in b, float&out part)
    {
        float first = 0;
        float last = 1;
        part = 0;
        for (int i = 0; i < 3; i++)
        {
            float start = a[i];
            float way = b[i] - a[i];
            float lower = box.Position[i];
            float upper = lower + box.Size[i];
            if (Math::Abs(way) < 1e-9f)
            {
                if (start < lower || start > upper) return false;
                continue;
            }
            float t1 = (lower - start) / way;
            float t2 = (upper - start) / way;
            first = Math::Max(first, Math::Min(t1, t2));
            last = Math::Min(last, Math::Max(t1, t2));
        }
        part = first;
        return first <= last;
    }

    string Describe()
    {
        if (target == Target::Finish || target == Target::Checkpoint) return Fixed(time / 1000, 6) + " s";
        if (target == Target::Trigger)
            return hit ? Fixed(time / 1000, 5) + " s, " + Fixed(speed, 3) + " km/h" : Fixed(score - FAILED, 3) + " m away from the trigger";
        return (weight < 1 ? Fixed(distance, 4) + " m, " : "") + Fixed(speed, 3) + " km/h at " + Fixed(time / 1000, 2) + " s";
    }
}

// ------------------------------------------------------------------ Inputs

class Pedal
{
    int time;
    InputType type;
    int value;
}

int PointCount(int ticks, int spacing, double shift)
{
    if (ticks < 2) return 1;
    int n = int((ticks - 1) / double(spacing) + shift + 0.999999) + 1;
    return n < 2 ? 2 : n;
}

int first = 0;                  // first tick that may change
int ticks = 0;                  // number of ticks that may change
array<int> baseSteer;           // steering in the time frame, one value per tick
array<Pedal> basePedals;
array<int> drivenSteer;         // what is in the event buffer now
array<Pedal> drivenPedals;
int drivenFrom = 0;              // where it may differ from nowSteer
int drivenUntil = 0;
array<uint> steerEvents;        // where these ticks are in the event buffer
int spacing = 10;               // ticks between two steering points
double shift = 0;               // moves the points, in parts of the spacing
int points = 0;
int windowFirst = 0;            // part of the time frame this round changes
int windowTicks = 0;
int windowSpacing = 10;
double steerSpread = 0;
double pedalSpread = 0;

int RaceTimeOf(const TM::InputEvent&in e) { return int(e.Time) - EVENT_ZERO; }

// Turns the steering in the time frame into one analog value per tick
void PrepareInputs(SimulationManager@ sim, int from, int until)
{
    auto buffer = sim.InputEvents;
    EventIndices ids = buffer.EventIndices;
    first = from / 10;
    ticks = until / 10 - first + 1;

    bool keyboard = false;
    int total = first + ticks + 1;
    for (uint i = 0; i < buffer.Length; i++)
    {
        int id = buffer[i].Value.EventIndex;
        if (id == ids.SteerLeftId || id == ids.SteerRightId) keyboard = true;
        total = Math::Max(total, RaceTimeOf(buffer[i]) / 10 + 2);
    }

    // Steering of the whole run
    array<int> steer(total);
    int value = 0;
    bool left = false;
    bool right = false;
    uint e = 0;
    for (int t = 0; t < total; t++)
    {
        while (e < buffer.Length && RaceTimeOf(buffer[e]) <= t * 10)
        {
            int id = buffer[e].Value.EventIndex;
            if (id == ids.SteerId) value = buffer[e].Value.Analog;
            else if (id == ids.SteerLeftId || id == ids.SteerRightId)
            {
                if (id == ids.SteerLeftId) left = buffer[e].Value.Binary;
                else right = buffer[e].Value.Binary;
                value = left == right ? 0 : (left ? -FULL_STEER : FULL_STEER);
            }
            e++;
        }
        steer[t] = value;
    }

    baseSteer.Resize(ticks);
    for (int i = 0; i < ticks; i++) baseSteer[i] = steer[first + i];

    // With keyboard steering the whole run is turned into analog steering,
    // otherwise a key held over the edge of the time frame would be lost
    for (int i = int(buffer.Length) - 1; i >= 0; i--)
    {
        int id = buffer[i].Value.EventIndex;
        int t = RaceTimeOf(buffer[i]) / 10;
        bool isSteer = id == ids.SteerId || id == ids.SteerLeftId || id == ids.SteerRightId;
        if (isSteer && (keyboard || (t >= first && t <= first + ticks))) buffer.RemoveAt(i);
    }
    for (int t = 0; t < total; t++)
    {
        bool within = t >= first && t < first + ticks;
        bool edge = t == first + ticks;
        bool changes = keyboard && (t == 0 ? steer[t] != 0 : steer[t] != steer[t - 1]);
        if (within || edge || changes) buffer.Add(t * 10, InputType::Steer, steer[t]);
    }

    basePedals.Resize(0);
    if (pedalSpread > 0)
    {
        for (uint i = 0; i < buffer.Length; i++)
        {
            Pedal p;
            if (!IsPedal(buffer[i], ids, p)) continue;
            // The first tick of the run keeps its gas press
            if (p.time > first * 10 && p.time < (first + ticks) * 10) basePedals.Add(p);
        }
    }
    drivenSteer = baseSteer;
    drivenFrom = 0;
    drivenUntil = ticks;
    drivenPedals.Resize(0);         // so that the first attempt writes them all
    FindSteerEvents(sim);
}

bool IsPedal(const TM::InputEvent&in e, const EventIndices&in ids, Pedal& p)
{
    TM::InputEvent copy = e;
    int id = copy.Value.EventIndex;
    p.time = RaceTimeOf(copy);
    if (id == ids.AccelerateId) p.type = InputType::Up;
    else if (id == ids.BrakeId) p.type = InputType::Down;
    else if (id == ids.GasId) p.type = InputType::Gas;
    else return false;
    if (p.type == InputType::Gas) p.value = copy.Value.Analog;
    else p.value = copy.Value.Binary ? 1 : 0;
    return true;
}

void FindSteerEvents(SimulationManager@ sim)
{
    auto buffer = sim.InputEvents;
    int id = buffer.EventIndices.SteerId;
    steerEvents.Resize(0);
    for (uint i = 0; i < buffer.Length; i++)
    {
        if (buffer[i].Value.EventIndex != id) continue;
        int t = RaceTimeOf(buffer[i]) / 10 - first;
        if (t >= 0 && t < ticks) steerEvents.Add(i);
    }
}

void MakeSteer(const array<double>& x, array<int>& steer)
{
    steer = baseSteer;
    for (int i = windowFirst; i < windowFirst + windowTicks; i++)
    {
        double at = double(i - windowFirst) / windowSpacing + shift;
        int k = int(at);
        if (k > points - 2) k = points - 2;
        double part = at - k;
        double offset = points < 2 ? x[0] : x[k] + (x[k + 1] - x[k]) * part;
        double v = baseSteer[i] + offset * steerSpread;
        steer[i] = Math::Clamp(int(Math::Round(float(Math::Clamp(float(v), -70000.0f, 70000.0f)))), -FULL_STEER, FULL_STEER);
    }
}

void MakePedals(const array<double>& x, array<Pedal>& pedals)
{
    pedals = basePedals;
    // A key never overtakes itself: every event stays behind the one before it
    dictionary last;
    for (uint i = 0; i < pedals.Length; i++)
    {
        int moved = int(Math::Round(float((basePedals[i].time + x[points + i] * pedalSpread) / 10))) * 10;
        string key = "" + int(pedals[i].type);
        int lowest = first * 10 + 10;
        int before;
        if (last.Get(key, before)) lowest = before + 10;
        int highest = (first + ticks - 1) * 10;
        for (uint j = i + 1; j < pedals.Length; j++) if (basePedals[j].type == pedals[i].type) highest -= 10;
        moved = Math::Max(lowest, Math::Min(highest, moved));
        pedals[i].time = moved;
        last.Set(key, moved);
    }
}

// Writes only what differs from the inputs of the attempt before
// (from, until: the ticks where the steering may differ from the best run)
void ApplyInputs(SimulationManager@ sim, const array<int>& steer, const array<Pedal>& pedals, int from, int until)
{
    auto buffer = sim.InputEvents;
    bool same = pedals.Length == drivenPedals.Length;
    for (uint i = 0; same && i < pedals.Length; i++) same = pedals[i].time == drivenPedals[i].time;
    if (!same)
    {
        EventIndices ids = buffer.EventIndices;
        Pedal p;
        for (int i = int(buffer.Length) - 1; i >= 0; i--)
        {
            int t = RaceTimeOf(buffer[i]);
            if (t <= first * 10 || t >= (first + ticks) * 10) continue;
            if (IsPedal(buffer[i], ids, p)) buffer.RemoveAt(i);
        }
        for (uint i = 0; i < pedals.Length; i++) buffer.Add(pedals[i].time, pedals[i].type, pedals[i].value);
        FindSteerEvents(sim);
        drivenPedals = pedals;
    }
    int a = Math::Min(from, drivenFrom);
    int b = Math::Max(until, drivenUntil);
    drivenFrom = from;
    drivenUntil = until;
    for (int i = a; i < b; i++)
    {
        if (steer[i] == drivenSteer[i]) continue;
        buffer[steerEvents[i]].Value.Analog = steer[i];
        drivenSteer[i] = steer[i];
    }
}

// Script text of the current inputs, without steering events that change nothing
string InputsText(SimulationManager@ sim)
{
    auto buffer = sim.InputEvents;
    int id = buffer.EventIndices.SteerId;
    array<TM::InputEvent> all;
    for (uint i = 0; i < buffer.Length; i++) all.Add(buffer[i]);

    int value = 0;
    buffer.Clear();
    for (uint i = 0; i < all.Length; i++)
    {
        if (all[i].Value.EventIndex == id)
        {
            if (all[i].Value.Analog == value) continue;
            value = all[i].Value.Analog;
        }
        buffer.Add(all[i]);
    }
    string text = buffer.ToCommandsText(InputFormatFlags(InputFormatFlags::DecimalTime | InputFormatFlags::Default));

    buffer.Clear();
    for (uint i = 0; i < all.Length; i++) buffer.Add(all[i]);
    return text;
}

// ------------------------------------------------------------------ Search

enum Phase { Off, Base, Check, Search, Save, Verify }

Phase phase = Phase::Off;
Attempt attempt;
Cma cma;
SimulationState@ startState = null;
int startTime = 0;
int inputsFrom = 0;
int inputsUntil = 0;
int baseEnd = 0;

double baseScore = 0;
double bestScore = 0;
bool bestHit = false;
string bestText = "";
array<int> bestSteer;
array<Pedal> bestPedals;
bool unsaved = false;

// The run that fine-tuning changes. It is the best run, except while it looks
// around: then it may become a little worse for a while.
double nowScore = 0;
int nowTick = 0;
array<int> nowSteer;
array<Pedal> nowPedals;
double savedScore = 0;
bool savedHit = false;

// States along that run, so an attempt can start right before its first change
array<SimulationState@> states;
int stateStep = 1;              // ticks between two of them
int statesGood = 0;             // so many still belong to it

array<double> x;
array<double> scores;
array<int> trySteer;
array<Pedal> tryPedals;
int member = 0;
double roundBest = 0;           // best score since the last restart
int roundBestAt = 0;            // and its generation
double roundStart = 0;          // best score of all when the round started
int growth = 1;
int roundHits = 0;              // attempts of this round that reached the target
double shrink = 1;              // makes the first changes smaller if all attempts miss
int rounds = 0;

uint64 startedAt = 0;
uint64 shownAt = 0;
uint64 printedAt = 0;
int runs = 0;
int shownRuns = 0;
int improvements = 0;

void OnSimulationBegin(SimulationManager@ sim)
{
    phase = Phase::Off;
    if (GetVariableString("controller") != ID) return;

    sim.RemoveStateValidation();
    baseEnd = sim.EventsDuration;

    // Without the finish event of the replay an attempt can drive on
    auto buffer = sim.InputEvents;
    int finishId = buffer.EventIndices.FinishLineId;
    for (int i = int(buffer.Length) - 1; i >= 0; i--)
        if (buffer[i].Value.EventIndex == finishId) buffer.RemoveAt(i);
    sim.SetSimulationTimeLimit(baseEnd + 10010 + 60000);

    attempt = Attempt();
    attempt.target = GetTarget();
    attempt.checkpoint = Math::Max(1, int(GetVariableDouble("cmaes_target_cp")));
    attempt.weight = Math::Clamp(float(GetVariableDouble("cmaes_weight")), 0.0f, 100.0f) / 100.0;
    attempt.minSpeed = GetVariableDouble("cmaes_condition_speed");
    attempt.point = Text::ParseVec3(GetVariableString("cmaes_target_point"));
    attempt.measureFrom = int(GetVariableDouble("cmaes_eval_min_time"));
    attempt.measureUntil = int(GetVariableDouble("cmaes_eval_max_time"));
    if (attempt.measureUntil <= 0 || attempt.measureUntil > baseEnd) attempt.measureUntil = baseEnd;
    attempt.giveUpAt = baseEnd + GIVE_UP_AFTER;

    inputsFrom = Math::Max(0, WholeTicks(GetVariableDouble("cmaes_inputs_min_time")));
    inputsUntil = Math::Max(0, WholeTicks(GetVariableDouble("cmaes_inputs_max_time")));
    spacing = Math::Max(1, WholeTicks(GetVariableDouble("cmaes_point_spacing")) / 10);
    steerSpread = Math::Max(1.0f, float(GetVariableDouble("cmaes_steer_spread")));
    pedalSpread = Math::Max(0.0f, float(GetVariableDouble("cmaes_pedal_spread")));

    print("\nCMA-ES: " + TARGET_NAMES[attempt.target] + ". Press Escape to stop.");
    if (attempt.target == Target::Trigger)
    {
        auto ids = GetTriggerIds();
        int number = int(GetVariableDouble("cmaes_target_trigger"));
        if (number < 1 || number > int(ids.Length)) { Fail(sim, "The chosen trigger does not exist. Add one in the trigger settings and choose it in the CMA-ES settings."); return; }
        attempt.box = GetTriggerByIndex(number - 1);
    }
    if (inputsFrom >= baseEnd) { Fail(sim, "\"Change inputs from\" is after the end of the replay."); return; }
    if (attempt.target == Target::Point && attempt.measureFrom >= attempt.measureUntil) { Fail(sim, "\"Measure from\" has to be before \"Measure until\"."); return; }

    double seed = GetVariableDouble("random_seed");
    rng.Seed(seed >= 0 ? uint64(seed) : Time::Now);
    @startState = null;
    bestHit = false;
    bestText = "";
    runs = 0;
    shownRuns = 0;
    improvements = 0;
    rounds = 0;
    growth = 1;
    shrink = 1;
    startedAt = Time::Now;
    shownAt = startedAt;
    printedAt = startedAt;
    phase = Phase::Base;
    print("Driving the base run...");
}

void OnCheckpointCountChanged(SimulationManager@ sim, int current, int target)
{
    if (phase != Phase::Off && sim.PlayerInfo.RaceFinished) sim.PreventSimulationFinish();
}

void OnSimulationEnd(SimulationManager@ sim, SimulationResult result)
{
    if (phase == Phase::Off) return;
    phase = Phase::Off;
    print("CMA-ES: the simulation ended.", Severity::Warning);
    @startState = null;
}

void Fail(SimulationManager@ sim, const string&in why)
{
    print("CMA-ES: " + why, Severity::Error);
    Leave(sim);
}

void Leave(SimulationManager@ sim)
{
    phase = Phase::Off;
    @startState = null;
    states.Resize(0);
    @attempt.before = null;
    sim.SetSimulationTimeLimit(0);
}

void OnSimulationStep(SimulationManager@ sim, bool userCancelled)
{
    if (phase == Phase::Off) return;
    if (userCancelled)
    {
        Save(sim);
        print("\nCMA-ES stopped after " + runs + " attempts, " + improvements + " improvements.");
        if (improvements > 0) print("Best: " + bestText + ", saved as " + GetVariableString("cmaes_result_filename"), Severity::Success);
        else if (runs > 0) print("Nothing better than the base run was found (" + bestText + ").");
        Leave(sim);
        return;
    }

    if (startState is null)
    {
        // Inputs of a tick work on the way to the next one
        if (sim.TickTime < inputsFrom - 10) return;
        @startState = sim.SaveState();
        startTime = sim.TickTime;
        attempt.saveFrom = startTime;
        attempt.Begin(sim);
        if (attempt.target == Target::Finish || attempt.target == Target::Checkpoint) @attempt.before = sim.SaveState();
        return;
    }

    if (phase == Phase::Save) { SaveStates(sim); return; }
    if (!attempt.Step(sim)) return;
    if (attempt.again) { Restart(sim); return; }

    if (phase == Phase::Base) BaseDone(sim);
    else if (phase == Phase::Check) CheckDone(sim);
    else if (phase == Phase::Verify) VerifyDone(sim);
    else TryDone(sim);
}

void Restart(SimulationManager@ sim, int firstChange = 0)
{
    int k = Math::Min(firstChange / stateStep, statesGood - 1);
    sim.RewindToState(k > 0 ? states[k] : startState, false);
    attempt.Begin(sim);
}

// Drives the run again from the last state that still belongs to it
void RefreshStates(SimulationManager@ sim)
{
    ApplyInputs(sim, nowSteer, nowPedals, 0, 0);
    if (statesGood < 1) { statesGood = 1; @states[0] = startState; }
    if (statesGood >= int(states.Length)) { NextTry(sim); return; }
    phase = Phase::Save;
    sim.RewindToState(states[statesGood - 1], false);
}

void SaveStates(SimulationManager@ sim)
{
    int gone = (sim.TickTime - startTime) / 10;
    if (gone < statesGood * stateStep) return;
    @states[statesGood] = sim.SaveState();
    statesGood++;
    if (statesGood < int(states.Length)) return;
    phase = Phase::Search;
    NextTry(sim);
}

// The best run is driven from the start now and then, it has to give the same result
void Verify(SimulationManager@ sim)
{
    phase = Phase::Verify;
    attempt.strict = false;
    attempt.cutoff = 1e30;
    if (bestHit && attempt.target != Target::Point) attempt.giveUpAt = bestTick + GIVE_UP_AFTER;
    ApplyInputs(sim, bestSteer, bestPedals, 0, ticks);
    Restart(sim);
}

void VerifyDone(SimulationManager@ sim)
{
    if (!attempt.hit && bestHit || Math::Abs(float(attempt.score - bestScore)) > 0.001f)
    {
        print("The best run gives another result when driven from the start: " + attempt.Describe() + ". The search goes on from this one.", Severity::Warning);
        bestScore = attempt.score;
        bestHit = attempt.hit;
        bestText = attempt.Describe();
        bestTick = attempt.hitTick;
        BackToBest(true);
    }
    phase = Phase::Search;
    NextTry(sim);
}

void BaseDone(SimulationManager@ sim)
{
    // Only a trigger tells how far away it is, so only there a run can still learn to reach it
    bool canLearn = attempt.target == Target::Trigger && attempt.score < FAILED + 1000;
    if (!attempt.hit && !canLearn)
    {
        Fail(sim, "The base run does not reach the target" + (attempt.minSpeed > 0 ? " with the lowest speed" : "") + ".");
        return;
    }
    baseScore = attempt.score;
    print("Base run: " + attempt.Describe(), Severity::Success);

    if (attempt.hit)
    {
        attempt.goal = attempt.place;
        attempt.hasGoal = true;
        if (attempt.target != Target::Point) SetLimits(attempt.hitTick);
        if (GetVariableBool("cmaes_keep_all_cps") || attempt.target == Target::Finish) attempt.neededCps = attempt.cps;
    }

    int end = attempt.target == Target::Point ? attempt.measureUntil : (attempt.hit ? attempt.hitTick : baseEnd);
    if (inputsUntil == 0 || inputsUntil > end - 10) inputsUntil = end - 10;
    if (inputsUntil <= inputsFrom) { Fail(sim, "There is no time between \"Change inputs from\" and the target."); return; }

    PrepareInputs(sim, inputsFrom, inputsUntil);
    if (int(steerEvents.Length) != ticks) { Fail(sim, "The inputs could not be prepared (" + steerEvents.Length + " of " + ticks + " ticks)."); return; }
    while (PointCount(ticks, spacing, 1) + int(basePedals.Length) > MAX_POINTS) spacing++;

    bestScore = attempt.score;
    bestHit = attempt.hit;
    bestText = attempt.Describe();
    bestTick = attempt.hitTick;
    unsaved = false;
    bestSteer = baseSteer;
    bestPedals = basePedals;

    // Drive the prepared inputs once: they have to give the same result
    phase = Phase::Check;
    ApplyInputs(sim, baseSteer, basePedals, 0, ticks);
    Restart(sim);
}

void SetLimits(int hitTick)
{
    attempt.giveUpAt = hitTick + GIVE_UP_AFTER;
    attempt.saveFrom = Math::Max(startTime, hitTick - 100);
}

void CheckDone(SimulationManager@ sim)
{
    if (Math::Abs(float(attempt.score - baseScore)) > 0.001f)
    {
        print("The base run turned into analog steering is not the same: " + attempt.Describe() + ". The search goes on from this one.", Severity::Warning);
        bestScore = attempt.score;
        bestHit = attempt.hit;
        bestText = attempt.Describe();
        bestTick = attempt.hitTick;
    }
    startedAt = Time::Now;
    shownAt = startedAt;
    printedAt = startedAt;
    savedScore = bestScore;
    savedHit = bestHit;
    stateStep = (ticks + MAX_STATES - 1) / MAX_STATES;
    states.Resize((ticks - 1) / stateStep + 1);
    statesGood = 0;
    BackToBest(true);
    string mode = GetVariableString("cmaes_mode");
    canLearnLine = mode != "fine";
    canFineTune = mode != "line";
    fine.Reset();
    phase = Phase::Search;
    if (canFineTune && bestHit) StartFine(sim);
    else StartRound(sim);
    if (phase == Phase::Search) NextTry(sim);
}

// Starts CMA-ES around the best run
void StartRound(SimulationManager@ sim)
{
    tuning = false;
    BackToBest();
    baseSteer = bestSteer;
    basePedals = bestPedals;
    shift = rounds == 0 ? 0 : rng.Uniform();

    // Later rounds also look at a part of the time frame, with points closer together
    windowFirst = 0;
    windowTicks = ticks;
    windowSpacing = spacing;
    if (rounds > 0 && basePedals.Length == 0)
    {
        int parts = 1 << int(rng.Uniform() * 4);
        windowTicks = Math::Max(Math::Min(ticks, 10), ticks / parts);
        windowFirst = int(rng.Uniform() * (ticks - windowTicks + 1));
        windowSpacing = Math::Max(1, spacing / parts);
    }
    points = PointCount(windowTicks, windowSpacing, shift);
    int dims = points + basePedals.Length;

    int population = int(GetVariableDouble("cmaes_population"));
    if (population <= 0) population = 4 + int(3 * Math::Log(float(dims)));
    population = Math::Max(4, population) * growth;

    // Later rounds also try smaller first steps
    double sigma = rounds == 0 ? 1.0 : Math::Pow(2.0f, float(-3 * rng.Uniform()));
    sigma *= shrink;
    cma.Start(dims, population, sigma);
    x.Resize(dims);
    scores.Resize(population);
    member = 0;
    roundBest = 1e30;
    roundBestAt = 0;
    roundHits = 0;
    roundStart = bestScore;
    rounds++;
    print("Round " + rounds + ": line, " + Fixed((first + windowFirst) / 100.0, 2) + " to " + Fixed((first + windowFirst + windowTicks - 1) / 100.0, 2) + " s, " + points + " steering points" + (basePedals.Length > 0 ? ", " + basePedals.Length + " gas and brake events" : "")
        + ", " + population + " attempts per generation, steering change " + int(sigma * steerSpread));
}

void NextTry(SimulationManager@ sim)
{
    int firstChange = windowFirst;
    if (tuning)
    {
        if (statesGood < int(states.Length)) { RefreshStates(sim); return; }
        firstChange = fine.Change(trySteer, tryPedals);
    }
    else
    {
        bool roundBegins = cma.generation == 0 && member == 0;
        if (roundBegins && statesGood <= firstChange / stateStep) { RefreshStates(sim); return; }
        cma.Ask(member, x);
        MakeSteer(x, trySteer);
        MakePedals(x, tryPedals);
        if (statesGood <= firstChange / stateStep) firstChange = 0;
    }
    // Only times are worth nothing when they come later than the best one
    bool timed = attempt.target == Target::Finish || attempt.target == Target::Checkpoint;
    double limit = tuning ? nowScore + SlackNow() : bestScore;
    attempt.cutoff = timed && bestHit ? limit : 1e30;
    attempt.strict = tuning && timed && bestHit;
    if (bestHit && attempt.target != Target::Point)
        attempt.giveUpAt = attempt.strict || (tuning && attempt.weight <= 0) ? nowTick + (slackRuns > 0 ? 10 : 0) : bestTick + GIVE_UP_AFTER;
    ApplyInputs(sim, trySteer, tryPedals, tuning ? fine.from : 0, tuning ? fine.until : ticks);
    Restart(sim, firstChange);
}

void TryDone(SimulationManager@ sim)
{
    runs++;
    double gain = (tuning ? nowScore + SlackNow() : bestScore) - attempt.score;
    bool better = gain > 0.00001;
    if (better && tuning)
    {
        gain = Math::Max(0.00001f, float(nowScore - attempt.score));
        fine.KeepChange();
        // States up to the first change still belong to the run
        int same = Math::Min(fine.kind == Kind::Press ? ticks : fine.from, FirstMoved(tryPedals, nowPedals));
        statesGood = Math::Min(statesGood, same / stateStep + 1);
        nowSteer = trySteer;
        nowPedals = tryPedals;
        nowScore = attempt.score;
        nowTick = attempt.hitTick;
    }
    if (attempt.score < bestScore - 0.00001) Improve(sim);
    ShowProgress(sim);
    if (tuning) FineDone(sim, better, gain);
    else LineDone(sim);
}

void LineDone(SimulationManager@ sim)
{
    scores[member] = attempt.score;
    if (attempt.hit) roundHits++;
    if (attempt.score < roundBest - 1e-7) { roundBest = attempt.score; roundBestAt = cma.generation; }

    if (++member == cma.lambda)
    {
        member = 0;
        cma.Tell(scores);
        // Presses only move by whole ticks, so they need a spread that is still felt
        for (uint i = 0; i < basePedals.Length; i++) cma.KeepSpread(points + i, 4.0 / pedalSpread);

        string why = "";
        double widest = SteerSpreadNow();
        if (bestHit && roundHits == 0 && cma.generation >= 5 && shrink * steerSpread > 20)
        {
            shrink /= 4;
            print("No attempt reached the target, trying smaller changes.");
            StartRound(sim);
        }
        else if (widest < 5) why = "the steering changes became tiny";
        else if (cma.generation - roundBestAt > 10 + 10 * cma.n / cma.lambda) why = "it stopped getting better";
        if (why != "")
        {
            growth = bestScore < roundStart ? 1 : Math::Min(8, growth * 2);
            print("Round over, " + why + " (generation " + cma.generation + ", best of this round: " + ScoreText(roundBest) + ").");
            if (canFineTune && bestHit) StartFine(sim);
            else StartRound(sim);
            Verify(sim);
            return;
        }
    }
    NextTry(sim);
}

// -------------------------------------------------------------- Fine-tuning

bool canLearnLine = true;
bool canFineTune = true;
bool tuning = false;
int bestTick = 0;
int fineRuns = 0;
double slack = 0;
int slackRuns = 0;

double SlackNow() { return fineRuns >= slackRuns ? 0.0 : slack * (1 - double(fineRuns) / slackRuns); }
double fineGain = 0;            // of this round
double fineRecent = 0;          // of its last FINE_CHECK attempts

// Something that is drawn at random, more often when it helped before
class Choice
{
    array<double> credit;

    void Start(int count)
    {
        credit.Resize(count);
        for (int i = 0; i < count; i++) credit[i] = 0;
    }

    int Draw()
    {
        double sum = 0;
        for (uint i = 0; i < credit.Length; i++) sum += credit[i];
        if (sum <= 0 || rng.Uniform() < 0.3) return int(rng.Uniform() * credit.Length);
        double at = rng.Uniform() * sum;
        for (uint i = 0; i < credit.Length; i++)
        {
            at -= credit[i];
            if (at < 0) return i;
        }
        return credit.Length - 1;
    }

    void Reward(int which, double amount)
    {
        for (uint i = 0; i < credit.Length; i++) credit[i] *= 0.98;
        credit[which] += amount;
    }
}

enum Kind { Offset, Hold, Bump, Slide, Press }

// Small changes on top of the best run: a few ticks at a time, one tick if that works best
class FineTuner
{
    Choice kinds;
    Choice lengths;             // 1, 2, 4, 8 ... ticks
    Choice sizes;               // 16, 32 ... 65536 of steering
    Choice counts;              // changes at the same time
    int kind = 0;
    int length = 0;
    int size = 0;
    int count = 0;
    double usualGain = 0;
    int from = 0;               // changed ticks
    int until = 0;
    array<int> delta;           // the last change
    int follow = 0;             // 1: same change again, -1: the opposite of it
    int nextFollow = 0;
    double oppositeRate = 0.1;  // how often the opposite and a new change help
    double newRate = 0.1;

    void Reset()
    {
        kinds.Start(pedalSpread > 0 && nowPedals.Length > 0 ? 5 : 4);
        int n = 1;
        while ((1 << n) <= ticks / 2) n++;
        lengths.Start(n);
        sizes.Start(13);
        counts.Start(3);
        usualGain = 0;
        nextFollow = 0;
    }

    // Returns the first tick that is different from the best run
    int Change(array<int>& steer, array<Pedal>& pedals)
    {
        steer = nowSteer;
        pedals = nowPedals;
        follow = nextFollow;
        nextFollow = 0;
        if (follow != 0)
        {
            for (int i = from; i < until; i++) steer[i] = Limit(steer[i] + follow * delta[i]);
            return from;
        }

        from = ticks - 1;
        until = 0;
        count = counts.Draw();
        kind = kinds.Draw();
        length = lengths.Draw();
        size = sizes.Draw();
        int start = ticks - 1;
        for (int c = 0; c < (1 << count); c++) start = Math::Min(start, One(steer, pedals));
        return start;
    }

    int One(array<int>& steer, array<Pedal>& pedals)
    {
        if (kind == Kind::Press) return MovePress(pedals);
        int n = Math::Max(1, int((1 << length) * (0.75 + 0.75 * rng.Uniform())));
        n = Math::Min(n, ticks);
        double by = 16 * Math::Pow(2.0f, float(size + rng.Uniform()));
        if (rng.Uniform() < 0.5) by = -by;
        // Starts up to n - 1 ticks before the time frame, so the first ticks have the same chance
        int a = int(rng.Uniform() * (ticks + n - 1)) - n + 1;
        int start = Math::Max(0, a);
        int end = Math::Min(ticks, a + n);
        from = Math::Min(from, start);
        until = Math::Max(until, end);
        int held = Limit(nowSteer[start] + by);
        int slide = Math::Min(5, 1 + size / 3);
        if (by < 0) slide = -slide;
        for (int i = start; i < end; i++)
        {
            if (kind == Kind::Offset) steer[i] = Limit(steer[i] + by);
            else if (kind == Kind::Hold) steer[i] = held;
            else if (kind == Kind::Bump) steer[i] = Limit(steer[i] + by * (1 - Math::Abs(float(2.0 * (i - a + 1) / (n + 1) - 1))));
            else steer[i] = nowSteer[Math::Clamp(i + slide, 0, ticks - 1)];
        }
        return start;
    }

    // The change is about to become part of the best run
    void KeepChange()
    {
        if (kind == Kind::Press || follow != 0) return;
        delta.Resize(ticks);
        for (int i = from; i < until; i++) delta[i] = trySteer[i] - nowSteer[i];
    }

    int MovePress(array<Pedal>& pedals)
    {
        int i = int(rng.Uniform() * pedals.Length);
        int far = Math::Max(1, int(pedalSpread / 10));
        int by = 10 * (1 + int(rng.Uniform() * far));
        int was = pedals[i].time;
        int to = was + (rng.Uniform() < 0.5 ? -by : by);
        int lowest = first * 10 + 10;
        int highest = (first + ticks - 1) * 10;
        for (uint j = 0; j < pedals.Length; j++)
        {
            if (int(j) == i || pedals[j].type != pedals[i].type) continue;
            if (int(j) < i) lowest = Math::Max(lowest, pedals[j].time + 10);
            else highest = Math::Min(highest, pedals[j].time - 10);
        }
        to = Math::Max(lowest, Math::Min(highest, to));
        pedals[i].time = to;
        return Math::Min(was, to) / 10 - first;
    }

    int Limit(double v) { return Math::Clamp(int(v), -FULL_STEER, FULL_STEER); }

    void Learn(bool better, double gain)
    {
        if (better && follow == 0)
        {
            usualGain = usualGain <= 0 ? gain : 0.95 * usualGain + 0.05 * gain;
            double amount = Math::Min(5.0f, float(gain / usualGain));
            kinds.Reward(kind, amount);
            counts.Reward(count, amount);
            if (kind != Kind::Press) { lengths.Reward(length, amount); sizes.Reward(size, amount); }
        }
        if (follow < 0) oppositeRate = 0.99 * oppositeRate + (better ? 0.01 : 0.0);
        if (follow == 0) newRate = 0.99 * newRate + (better ? 0.01 : 0.0);
        if (kind == Kind::Press && follow == 0) return;

        // What helped once may help again, what made it worse may help the other way round
        if (better) nextFollow = 1;
        else if (follow == 0 && (oppositeRate >= newRate || rng.Uniform() < 0.1)) nextFollow = -1;
        if (nextFollow == 0) return;
        if (follow == 0 && !better) KeepChange();
        else if (follow < 0) for (int i = from; i < until; i++) delta[i] = -delta[i];
    }
}

FineTuner fine;

// Lets fine-tuning go on from the best run again
void BackToBest(bool all = false)
{
    int same = 0;
    if (!all) while (same < ticks && nowSteer[same] == bestSteer[same]) same++;
    if (!all) same = Math::Min(same, FirstMoved(nowPedals, bestPedals));
    statesGood = Math::Min(statesGood, same / stateStep + 1);
    nowSteer = bestSteer;
    nowPedals = bestPedals;
    nowScore = bestScore;
    nowTick = bestTick;
    drivenFrom = 0;
    drivenUntil = ticks;
}

int FirstMoved(const array<Pedal>& a, const array<Pedal>& b)
{
    int same = ticks;
    for (uint i = 0; i < a.Length; i++)
        if (a[i].time != b[i].time) same = Math::Min(same, Math::Min(a[i].time, b[i].time) / 10 - first);
    return same;
}

// Looking around: at first the run may become worse by "slack", then less and less
void StartFine(SimulationManager@ sim, bool lookAround = false)
{
    tuning = true;
    BackToBest();
    slack = 0;
    slackRuns = 0;
    if (lookAround)
    {
        slack = Math::Max(0.001f, float(baseScore - bestScore)) * 0.2 * Math::Pow(2.0f, float(-7 * rng.Uniform()));
        slackRuns = int(500 * Math::Pow(2.0f, float(3 * rng.Uniform())));
    }
    fineRuns = 0;
    fineGain = 0;
    fineRecent = 0;
    fine.nextFollow = 0;
    rounds++;
    print("Round " + rounds + ": fine-tuning" + (lookAround ? ", looking around (up to " + Fixed(slack, 4) + " worse for " + slackRuns + " attempts)" : ""));
}

void FineDone(SimulationManager@ sim, bool better, double gain)
{
    fineRuns++;
    fine.Learn(better, gain);
    if (better && fineRuns > slackRuns) { fineGain += gain; fineRecent += gain; }
    bool stalled = false;
    if (fineRuns > slackRuns && (fineRuns - slackRuns) % FINE_CHECK == 0) { stalled = fineRecent <= 0.02 * fineGain; fineRecent = 0; }
    if (stalled)
    {
        print("Round over, fine-tuning hardly gets better (attempt " + runs + ", " + ScoreText(bestScore) + ").");
        if (!canLearnLine || rng.Uniform() < LOOK_SHARE) StartFine(sim, true);
        else StartRound(sim);
        Verify(sim);
        return;
    }
    NextTry(sim);
}

const int FINE_CHECK = 500;     // attempts after which the progress is judged
const double LOOK_SHARE = 0.5;  // rounds that look around instead of trying a new line


double SteerSpreadNow()
{
    double widest = 0;
    for (int i = 0; i < points; i++) widest = Math::Max(float(widest), float(cma.Spread(i)));
    return widest * steerSpread;
}

string ScoreText(double score)
{
    if (score >= FAILED) return "target missed";
    if (attempt.target == Target::Finish || attempt.target == Target::Checkpoint) return Fixed(score / 1000, 6) + " s";
    if (attempt.weight >= 1) return Fixed(-score, 4) + " km/h";
    if (attempt.weight > 0) return Fixed(score, 4) + " points, lower is better";
    return attempt.target == Target::Trigger ? Fixed(score / 100, 6) + " s" : Fixed(score, 4) + " m";
}

void Improve(SimulationManager@ sim)
{
    bestScore = attempt.score;
    bestHit = attempt.hit;
    bestText = attempt.Describe();
    bestTick = attempt.hitTick;
    bestSteer = trySteer;
    bestPedals = tryPedals;
    improvements++;
    if (attempt.hit && attempt.target != Target::Point) SetLimits(attempt.hitTick);
    unsaved = true;
}

// How much better than the run that was saved last
string Gain()
{
    if (!savedHit || !bestHit) return "";
    double better = savedScore - bestScore;
    if (attempt.target == Target::Finish || attempt.target == Target::Checkpoint) return " (-" + Fixed(better, 4) + " ms)";
    if (attempt.weight >= 1) return " (+" + Fixed(better, 4) + " km/h)";
    if (attempt.weight > 0) return " (" + Fixed(better, 4) + " points better)";
    if (attempt.target == Target::Trigger) return " (-" + Fixed(better * 10, 4) + " ms)";
    return " (" + Fixed(better, 4) + " m closer)";
}

void Save(SimulationManager@ sim)
{
    if (!unsaved) return;
    unsaved = false;
    print("Better: " + bestText + Gain() + ", attempt " + runs, Severity::Success);
    savedScore = bestScore;
    savedHit = bestHit;

    string file = GetVariableString("cmaes_result_filename");
    if (file == "") { print("No result file is set, so this run is not saved.", Severity::Warning); return; }
    ApplyInputs(sim, bestSteer, bestPedals, 0, ticks);
    CommandList list;
    list.Content = "# CMA-ES: " + bestText + ", attempt " + runs + "\n" + InputsText(sim);
    if (!list.Save(file)) print("Could not save " + file, Severity::Error);
}

void ShowProgress(SimulationManager@ sim)
{
    uint64 now = Time::Now;
    if (now - shownAt < 1000) return;
    float perSecond = (runs - shownRuns) * 1000.0f / float(now - shownAt);
    shownAt = now;
    shownRuns = runs;
    Save(sim);
    string text = "Best: " + bestText + " | attempts: " + runs + " | per second: " + Fixed(perSecond, 0)
        + " | round " + rounds + (tuning ? ", fine-tuning" : ", generation " + cma.generation + " | steering change: " + int(SteerSpreadNow()));
    SetConsoleWindowTitle("CMA-ES | " + text);
    if (now - printedAt < 10000) return;
    printedAt = now;
    print(text);
}
