#ifndef ATG_ENGINE_SIM_WAVEGUIDE_PIPE_H
#define ATG_ENGINE_SIM_WAVEGUIDE_PIPE_H

#include "gas_pipe.h"
#include "spin_threads.h"

#include <atomic>
#include <memory>
#include <vector>

class WaveguideBank;

// A pipe as two pressure waves in each of its sections, one travelling each way along a delay line (a digital
// waveguide), one step of the simulation to a sample: the PipeModel::Waveguide in place of GasPipe, at a small
// part of its cost. Where the width changes, the waves part as the gas's mass flow and pressure must stay
// continuous. Strong waves outrun weak ones and steepen. A silencer is cut into short pieces, and at the
// junctions between them the gas flows into its packing and back, through GasPipe's own layers of fibre. A
// catalyst's honeycomb takes the highs out of the moving part of each wave, never its steady pressure. At the ends the gas flows through
// valves, the throttle and the junctions into volumes as nozzles, solved together with the wave arriving there,
// and the open end reflects the low frequencies and radiates the rest.
//
// The waves are Riemann's invariants x+ and x- in pascals about the outside air's pressure pa: with
// y = 1 + (x+ + x-) / (7 pa) the pressure is pa y^7, and the gas's mass flow is A y^5 (x+ - x-) / a0. Each section has a temperature at its mean pressure, which the gas flowing in brings
// and the walls take; as it warms, its pressure rises, and the speed of sound and with it the delay glide
// after it. The mass of gas is kept, to the rounding of the floats. What the waves leave out: the gas does
// not mix its kinds along the pipe (nor does GasPipe's), and the friction of steady flow along the walls.
//
// A pipe is stepped by a WaveguideBank, which steps all the pipes of an engine together, or by step().
class WaveguidePipe {
    friend class WaveguideBank;

    public:
        using Section = GasPipe::Section;
        using Kind = GasPipe::Kind;
        using End = GasPipe::End;

        // What a pass along a section takes from the moving part of its waves: `order` one-pole low-passes at
        // `cutoff` (Hz), of which a share `pass` of the highs gets past all the same. The steady part passes
        // whole. Between whole orders, the outputs of the poles either side are mixed.
        struct Loss {
            double cutoff = 0, pass = 1, order = 0;
        };
        // The loss of a section of this kind, as fitted against GasPipe's: none so far. A silencer's packing
        // and a catalyst's channels take their sound by themselves.
        static Loss lossOf(const Section &section);
        // What a wave loses of its highs where the pipe widens or narrows at once, reflected or passed on: a
        // pole at a cutoff that rises with the speed of sound c (m/s) and falls with the ratio of the areas.
        // None where they differ by less than a tenth.
        static Loss jumpLoss(double area, double nextArea, double c);
        static constexpr int MaxLossOrder = 6;

        struct Parameters {
            std::vector<Section> sections;
            // The gas in it at the start, at rest.
            double pressure = 101325.0;
            double temperature = 298.15;
            // The walls' temperature at the start; then they settle as GasPipe's do.
            double wallTemperature = 298.15;
            double heatTransfer = 1.0;
            double outsideHeat = 30.0;
            double ambientPressure = 101325.0;
            double ambientTemperature = 298.15;
            // Each section's loss over its whole length instead of its kind's: an air filter's, or for fitting.
            // It is spread over the pieces the section is cut into.
            std::vector<Loss> losses;
            // How much of the highs is lost at sudden changes of width, of what GasPipe's cells of 1 cm lose there
            // (more than 0). Cells of 5 mm lose far less: with a third, engine bays are up to 10 dB brighter at
            // 4 kHz, much as with those. In exhausts it hardly matters to the sound, but strong pulses blow more of
            // them up with less.
            double jumpLoss = 1.0;
            // Whether gas far hotter than the pipe's own is blown back into it: an intake runner's, from a cylinder whose
            // valves are both open. Three to four times as thin as the charge, it pushes as much more of it out, and
            // leaves again first and as easily.
            bool followsHotGas = false;
            // Whether the outside air that its open end draws in between the pulses is followed: an exhaust's. It is
            // three times as dense as the gas, and the next pulse has to push it out first. Mixed into the sections'
            // gas instead, exhausts were up to 13 dB off at 500 Hz to 1 kHz at 2500 rpm.
            bool drawsAir = false;
            // For tests: a silencer's packing left out.
            bool packing = true;
        };

    public:
        WaveguidePipe();
        ~WaveguidePipe();
        WaveguidePipe(const WaveguidePipe &) = delete;
        WaveguidePipe &operator=(const WaveguidePipe &) = delete;

        void initialize(const Parameters &params);

        // Advances the gas by dt, alone: prepare(), a step of a bank of this pipe only, and finish().
        void step(double dt, const End &start, const End &end);

        // A step in parts, as GasPipe's: prepare() notes the ends and the volumes there as they stand, the
        // bank's run() moves the waves, and finish() hands what crossed the ends to the volumes.
        void prepare(double dt, const End &start, const End &end);
        void finish();
        // The step between them for a pipe that no bank steps: on a bank of its own.
        void runAlone();

        // Over the last step, as GasPipe's: the mass that left through each end (kg, out of the pipe is
        // positive), and the outside air pushed away through the end.
        double startMass() const { return m_startMass; }
        double endMass() const { return m_endMass; }
        double endDisplaced() const { return m_endDisplaced; }
        double startMassFlow() const { return m_startMassFlow; }
        double endMassFlow() const { return m_endMassFlow; }

        // The sections as given, not the pieces a silencer is cut into.
        int sectionCount() const { return static_cast<int>(m_firstPiece.size()); }
        // The pressure (Pa) and the mass flow towards the end (kg/s) at the start of a section, and the
        // pressure where the last one ends, as the waves stand.
        double pressureAt(int section) const;
        double flowAt(int section) const;
        double endPressure() const;
        double temperature(int section) const { return m_sections[m_firstPiece[section]].temperature; }
        // The gas in the pipe (kg), from the waves in it: for tests.
        double totalMass() const;

        static double molarMass() { return GasPipe::molarMass(); }

    private:
        // A value that each step uses, worked out as the gas settles: what it is to change by, it changes by over
        // the next two periods until the gas settles again, faster and then slower (a triangle, as the waves'
        // levels rise). A jump at every settling buzzes at their rate, and so does a change of its slope, as the
        // open end radiates how fast the flow changes.
        struct Glide {
            double value = 0, target = 0;
            double by = 0, more = 0, last = 0;
            void set(double x) { value = target = x; by = more = last = 0; }
            void step() { value += by; by += more; }
            void aim(double x, int steps) {
                const double change = x - target, weight = 1.0 / (static_cast<double>(steps) * steps);
                // From where it is, which rounding has moved a little.
                value = target - 0.5 * last;
                by = (0.5 * change + (steps - 0.5) * last) * weight;
                more = (change - last) * weight;
                last = change;
                target = x;
            }
            operator double() const { return value; }
        };

        // A value that goes from one settling's to the next in a straight line.
        struct Ramp {
            double value = 0, by = 0;
            void step() { value += by; }
            void aim(double x, int steps) { by = (x - value) / steps; }
            operator double() const { return value; }
        };

        struct SectionState {
            double length = 0, area = 0;
            Kind kind = Kind::Plain;
            double packing = 0, packingArea = 0;
            Loss loss;
            double perimeter = 0, diameter = 0;
            // The gas's temperature, the wall's, and the mean of the mass flow through it (kg/s, towards the
            // end), which carries the sound with it and the heat to the walls.
            double temperature = 298.15, wall = 298.15;
            // The temperature of its packing's fibres, and of the gas in it, and what they and the walls follow: how
            // much heat the gas gives (W/(m K)), and that times its temperature (as GasPipe has it).
            double fibre = 298.15, insideHeat = 0, insideHeatTemperature = 0;
            // The speed of sound the delays follow, and the admittance A y / c (A over the speed of sound its gas
            // would have at the outside air's pressure, the invariants' reference).
            double c = 345, admittance = 0;
            // The mean of its invariants, x (Pa), its y = 1 + x / (7 pa) and its density against the reference's,
            // y^5, as last settled.
            double meanInvariant = 0, ratio = 1, density = 1;

            // The temperature, that of the rest, the admittance and the speed of sound as each step uses them.
            Glide stepTemperature, stepRest, stepAdmittance, stepSpeed;
            // The mean pressure of its waves (absolute), and (gamma - 1) / gamma, by which its gas warms as
            // they compress it: (p / mean)^kappa, or near enough 1 + kappa (p - mean) / mean.
            double pressure = 101325.0, kappa = 0.2857;
            // Summed over the steps since the temperatures were last worked out: the mass flow through its start
            // and its end (kg/s), and the gas that flowed in (kg) and that times its temperature, brought to
            // the section's mean pressure.
            double flowIn = 0, flowOut = 0, massIn = 0, heatIn = 0;
            // The gas that came in last through its start and its end (kg, and that times its temperature at the
            // section's mean pressure), which leaves first when the flow turns round; and the temperature of the
            // rest of its gas. The section's own temperature is the mean of all three.
            // In layers, the last one outermost: what came in last leaves first. (A cylinder's burnt gas blown back into
            // a runner lies behind the charge it pushed out at the end of the last intake stroke, twice as hot.)
            struct Slug {
                struct Layer { double mass = 0, heat = 0; };
                static constexpr int MostLayers = 6;
                Layer layers[MostLayers];
                int count = 0;
                void add(double mass, double T, double room);
                // Takes the mass from the outermost ones, and gives the heat in it: `restT` past them.
                double take(double mass, double restT);
                // The mean temperature of the outermost gas of this mass.
                double temperature(double mass, double restT) const;
                void warm(double to, double share);
                void scale(double by) { for (int i = 0; i < count; ++i) layers[i].heat *= by; }
                double mass() const { double sum = 0; for (int i = 0; i < count; ++i) sum += layers[i].mass; return sum; }
                double heat() const { double sum = 0; for (int i = 0; i < count; ++i) sum += layers[i].heat; return sum; }
            };
            Slug slugs[2];
            double slugRoom = 0, restTemperature = 298.15;
            // The gas in it (kg), counted from what has crossed its faces since it was laid out: its waves are led
            // to it, so that over time a pipe gives what it took and no more.
            double gas = 0;
            // The lines of its forward and its backward wave in the bank.
            int forward = -1, backward = -1;
            // The packing at the junction after it, in m_liners, or -1.
            int liner = -1;
            // The temperature of what is in it over its hot gas's, for the outside air among it.
            double cool = 1;
            Glide stepCool;
            // The waves' gamma of 1.4 over that of what is in it: how much faster than they say it moves.
            Glide stepPerAir;
            // The two together as the last step had them, and the admittance in this step.
            double pace = 1, airAdmittance = 0;
            bool hasAir() const { return cool < 1 || stepCool < 1 - 1e-9; }
            // At the junction after it (where there is no packing): the drop in pressure through it per square
            // of the mass flow (Pa / (kg/s)^2), towards the end and back: the walls' friction over half of each
            // piece, and at a change of width Bernoulli's, less the jet's loss into a wider side (Borda-Carnot):
            // below 0 where slowing down gives back more pressure than the walls take.
            // They go there step by step: jumping at every settling, they were heard as a line at its 10 kHz.
            Ramp lossForward, lossBackward;
            // And what of it warms the gas: the friction and the jet's loss, not the change of speed.
            double heatForward = 0, heatBackward = 0;
            // The part of it that goes with the density behind a narrowing.
            Ramp speedForward, speedBackward;
            // And what grows with the flow itself (Pa per kg/s): a honeycomb's laminar friction, over half of
            // each piece.
            Ramp resistance;
        };

        // The packing of a silencer around a junction between two of its pieces: GasPipe's layers, for this
        // length of pipe, and its links between them by the same trapezoidal rule. The junction itself holds
        // no gas: its pressure is what the waves bring less what flows into the packing, p = P - Z f.
        struct LinerState {
            static constexpr int Layers = GasPipe::PackingLayers;
            double length = 0;
            // How much more the flow past it counts than at a junction (see Gathered in waveguide_pipe.cpp).
            double carried = 1;
            double resistance[Layers] = {}, inertance[Layers] = {}, volume[Layers] = {};
            // The gas in each layer and flowing into it, per metre of pipe, and the junction's pressure
            // (absolute) in the last step.
            double layers[Layers] = {}, flows[Layers] = {};
            double pressure = 0;
            // Set as the gas settles: Z (Pa per kg/s per metre), how each layer's pressure rises per kg/m,
            // each link's keep and gain (see GasPipe::packingFlow), and the system for the new flows,
            // already eliminated: what each row takes of the one before, its upper entry and 1 / diagonal.
            double impedance = 0;
            double slope[Layers] = {}, keep[Layers] = {}, gain[Layers] = {};
            // The slopes the layers' pressures are read with in each step, gliding to those as the gas warms
            // (the system for the flows keeps the settled ones: they move it by little).
            double stepSlope[Layers] = {}, slopeGlide[Layers] = {};
            double eliminate[Layers] = {}, upper[Layers] = {}, inverse[Layers] = {};
        };
        // Steps a liner, P the junction's pressure (absolute) as the waves alone would make it; returns the
        // mass flow into the packing, per metre.
        static double linerFlow(LinerState &liner, double P, double dt);

        struct EndState {
            End end;
            // Where the last step's face stood between that of a shut end (0) and the volume's pressure (1): the next
            // solve starts there.
            double share = 0;
            // How fast what a restriction lets through strayed from the waves' flow with the face's pressure there.
            double slope = 0;
            // How much the volume's pressure changes for each kg that flows in or out (Pa/kg), as it is
            // squeezed or let expand: 0 for the open air.
            double stiffness = 0;
            // The volume's place in the bank's m_taken, or -1 for none.
            int group = -1;
            // How many ends are worked out before it at that volume.
            int turn = 0;
            // What it took from its volume in the last step (kg).
            double taken = 0;
            // How much more room than the section's gas what flows takes, and how much of that the waves still hold (kg of
            // the section's gas).
            double hotness = 1, owed = 0;
            // How much less room it takes at its speed and pressure at the face than at rest at the section's.
            double cooling = 1;
            // How much hotter than the rest of the section's gas what passed last was, over about half of HotEdge.
            double passed = 1;
            // Open, or an intake runner's mouth: the reflection's low-pass.
            float lowPass = 0, lowPassCoefficient = 1;
        };

        // The wave leaving into the pipe from an end, from the wave arriving there; and the mass flow into
        // the pipe (kg/s) and the pressure at the end (Pa, about the outside air's).
        float endWave(EndState &e, const SectionState &s, float arriving, double *flowIn, double *face) const;
        // The pressure of an end's volume after what the ends worked out before it in this step took from it.
        double volumePressure(const EndState &e) const;
        // Gas flowing into a section through its start (0) or end (1), T its temperature at the section's mean
        // pressure; and gas flowing out there: its temperature.
        static void enter(SectionState &s, int side, double mass, double T);
        static double leave(SectionState &s, int side, double mass);
        // Counts what an end took from its volume in this step (kg).
        void take(EndState &e, double mass);
        static double slowestBack(double x, double pa), fastestOn(double x, double pa);
        static double flowOf(double admittance, double a, double x, double pa);
        static double leavingWave(double admittance, double a, double q, double x, double pa);
        // The face's pressure at a restriction into a volume, solved with the wave arriving.
        double orifice(EndState &e, const SectionState &s, double k, float arriving, double *hotness) const;
        // One step's scattering of the waves arriving into those leaving, once what glides between two settlings has
        // gone on by the step: at the ends, each in its turn at its volume (false while it isn't its turn yet: call it
        // again), and at every junction between, before that or after it. Then what crossed the ends is counted.
        void glideOn(const float *arriving, const float *leaving);
        bool meetEnds(const float *arriving, float *leaving);
        void scatter(const float *arriving, float *leaving);
        // The same for the junctions after the pieces from the one to before the other.
        struct Junctions;
        void scatter(const float *arriving, float *leaving, int from, int to);
        void countEnds(const float *arriving, const float *leaving);
        // The temperatures, the walls and the delays, every few steps.
        void settle(double dt, int steps);
        void reset();
        // The gas (kg) in a section as the waves in it now make it, each place as dense as its own pressure.
        double heldGas(const SectionState &s) const;
        // Whether a bank has laid out its lines, at its first step.
        bool isLaidOut() const { return m_bank != nullptr && !m_sections.empty() && m_sections[0].forward >= 0; }

        // Sets each liner's numbers from the gas of the pieces around it.
        void settleLiners(double dt);

        int pieceCount() const { return static_cast<int>(m_sections.size()); }

        // The pieces, and where each section's first is among them.
        std::vector<SectionState> m_sections;
        // How many of its ends have had their turn in this step.
        int m_endsMet = 0;
        // The outside air drawn into the open end: how many of the last pieces it may reach, how long they are together,
        // how far in it is (m) and its temperature.
        int m_airPieces = 0;
        double m_airRoom = 0, m_airDrawn = 0, m_airBefore = 0, m_airTemperature = 298.15;
        void drawAir(const float *arriving, const float *leaving);
        std::vector<int> m_firstPiece;
        std::vector<LinerState> m_liners;
        bool m_linersSettled = false;
        EndState m_ends[2];
        // The most a part of a wave may arrive later than its time, in steps.
        float mostLate() const;
        bool m_followsHotGas = false;
        double m_ambientPressure = 101325.0, m_ambientTemperature = 298.15;
        double m_jumpLoss = 1;
        double m_initialPressure = 101325.0;
        double m_ambientDensity = 1.18;
        // Whether it has written that its ends gave no number (once).
        bool m_reportedFailure = false;
        double m_heatTransfer = 1.0, m_outsideHeat = 30.0;
        double m_dt = 0;
        // What meetEnds() worked out: the mass flow into the pipe (kg/s) and the pressure at each end's face (Pa,
        // about the outside air's).
        double m_flowIn[2] = { 0, 0 }, m_face[2] = { 0, 0 };
        // Its lines in the bank, from the first to before the last.
        int m_firstLine = 0, m_lastLine = 0;
        // Over the step, the mass and energy that left through each end.
        double m_leftMass[2] = { 0, 0 }, m_leftEnergy[2] = { 0, 0 };
        double m_startMass = 0, m_endMass = 0, m_endDisplaced = 0;
        double m_startMassFlow = 0, m_endMassFlow = 0;

        WaveguideBank *m_bank = nullptr;
        // Whether each section's gas is counted yet: from the first step on.
        bool m_gasCounted = false;
        // The bank of step(), of this pipe alone.
        std::unique_ptr<WaveguideBank> m_ownBank;
};

// Steps many WaveguidePipes together, a step at a time: the lines of all their sections in one set of arrays,
// read, filtered and written in loops over each pipe's, and in between its junctions and ends.
//
// It may share the pipes out among threads, each pipe whole. They meet only at the volumes: the ends there take
// their turns in the order of the pipes, on whatever threads, so that the sound is the same to the bit.
class WaveguideBank {
    public:
        WaveguideBank();
        ~WaveguideBank();

        // Adds a pipe, initialised. The bank is laid out at the first run().
        void add(WaveguidePipe *pipe);
        int pipeCount() const { return static_cast<int>(m_pipes.size()); }
        // How long the walls take to follow the gas (s), as GasPipe's.
        void setWallFollowTime(double seconds) { m_wallFollowTime = seconds; }

        // How many threads it may step the pipes on, the caller's among them (SpinThreads): it takes no more than
        // the longest pipe leaves work for. threads() is how many it took, from the first run() on.
        void setThreads(int threads);
        int threads() const { return static_cast<int>(m_shares.size()); }

        // Steps every pipe added, each from what its prepare() set up; then each pipe's finish() hands what
        // crossed its ends to the volumes there. The step is the pipes' dt, the same for all.
        void run();

    private:
        friend class WaveguidePipe;

        void build(double dt);
        // Shares the pipes out among the threads.
        void share();
        // A thread's part of a step.
        void work(int thread);
        // The waves arriving at the far ends of a pipe's lines, and those leaving written to them.
        void read(const WaveguidePipe &pipe);
        static constexpr int LinesAtOnce = 32;
        void read(int from, int to);
        void write(const WaveguidePipe &pipe);
        void write(int from, int to, float late);
        // After the pipe has settled: what its lines glide by until the next settling.
        void glide(const WaveguidePipe &pipe);
        // Raises every sample of a line, and what its filters hold, gliding there over the steps until the
        // next settle: a step every few samples would buzz at their rate.
        void raise(int line, float by);
        // What it raises at once, with what arrives in this step.
        void raiseNow(int line, float by, float byMean);

        std::vector<WaveguidePipe *> m_pipes;
        double m_dt = 0;
        int m_settleCount = 0;
        int m_settleSteps = 16;     // steps from one settling to the next
        double m_wallFollowTime = GasPipe::WallFollowTime;

        // Per line: where its samples start in m_buffer, the size of its ring (a power of two) less one, and
        // where it wrote last.
        std::vector<int> m_start, m_mask, m_write;
        std::vector<float> m_buffer;
        // Beside each sample, in steps, the age at which it arrives at the line's far end: its own travel
        // time, so that a wave steepens by its own pressure. As a time warp of each sample by its own
        // pressure, it brings every pulse's gas whole, however its front steepens.
        std::vector<float> m_travel;
        // How much the wave changes at each sample, half of it to each side (Pa).
        std::vector<float> m_changes;
        // The samples written last that go as one shock: how many before the last, the sum of their changes, and of
        // those times when each would have the last arrive; and when the last itself would arrive.
        struct Front { float weight = 0, sum = 0, wanted = 0; int length = 0; };
        std::vector<Front> m_front;
        // Per line: its delay in steps now and the one it glides to; how many steps a pascal of the wave's
        // moving part brings it sooner, the number it glides to and by how much each step (a jump at every
        // settling would buzz at its rate); and the arriving wave's slow mean, which the moving part is taken
        // about.
        std::vector<float> m_delay, m_targetDelay, m_delayGlide, m_samplesPerPascal, m_targetSamplesPerPascal, m_steepGlide;
        // And where outside air comes and goes, the delay's glide along a curve, as the levels'.
        std::vector<float> m_delayGlideStep, m_aimedDelay, m_lastDelayChange;
        // What the pipes have taken from each volume in this step so far (kg): the ends worked out later see
        // its pressure after that, and after what those still to come took in the last step (m_expected). Its
        // volumes, in the same order.
        std::vector<double> m_taken, m_expected;
        std::vector<const GasSystem *> m_volumes;
        // How many ends have been worked out at each volume in this step, each on a cache line of its own.
        struct alignas(64) Turn { std::atomic<int> done{ 0 }; };
        std::unique_ptr<Turn[]> m_turns;
        std::vector<float> m_mean;
        // Per line: how far its level glided since the last settling (the rise and the lead, not the waves).
        std::vector<float> m_glided;
        // Per line: the loss, its low-passes' coefficient, the share of the highs that passes them and how many
        // there are; their states, MaxLossOrder to a line.
        std::vector<float> m_lossCoefficient, m_lossShelf, m_low, m_lossBlend;
        std::vector<int> m_lossOrder;
        // Per line: the wave arriving at its far end in this step, and the one leaving its near end.
        std::vector<float> m_arriving, m_leaving;
        // Per line: the age it read at in the last step, and the travel time it gave the last sample.
        std::vector<float> m_readAge, m_lastTravel;
        // Per line: its steady part, added to every sample as it is read (and taken off as it is written). The
        // samples hold only the moving part about it, so that as the delay changes, what enters or leaves the
        // line carries none of the steady pressure: under a runner's vacuum, it would move gas that never
        // moved. What it is to rise by, gathered as the gas settles, it rises by over the next two periods
        // until the gas settles again, faster and then slower (a triangle): so how fast it rises never jumps.
        // The open end radiates how fast it rises, and a jump at every settling would buzz at its rate.
        // m_glide is how much it rises in this step, and m_glideStep how much more in each next one.
        std::vector<float> m_level, m_raise, m_lastRaise, m_glide, m_glideStep;
        // The last sample written to each line: a front steeper than a few steps is spread over them.
        std::vector<float> m_written;
        // What that kept back of each line's wave and hasn't given yet, in steps' worth of pressure.
        std::vector<float> m_owed;
        float m_meanCoefficient = 1;
        // How much of the way to its gas's pressure a section's waves are led each time the gas settles.
        double m_levelRate = 1;
        // How far the smoothed values move towards their target each step, or each time the temperatures are
        // worked out: the mean flow and the speed of sound.
        double m_speedRate = 1;

        int m_threadsAllowed = 1;
        // Whether the gas settles in this step.
        bool m_settles = false;
        // The pipes of each thread, in the bank's order: so no two wait for each other. Empty before share().
        std::vector<std::vector<WaveguidePipe *>> m_shares;
        // The last to be made and the first to go: its threads use the rest.
        std::unique_ptr<SpinThreads> m_workers;
};

#endif /* ATG_ENGINE_SIM_WAVEGUIDE_PIPE_H */
