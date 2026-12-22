#ifndef ATG_ENGINE_SIM_WAVEGUIDE_PIPE_H
#define ATG_ENGINE_SIM_WAVEGUIDE_PIPE_H

#include "gas_pipe.h"

#include <memory>
#include <vector>

class WaveguideBank;

// A pipe as two pressure waves in each of its sections, one travelling each way along a delay line (a digital
// waveguide), one step of the simulation to a sample: the PipeModel::Waveguide in place of GasPipe, at a small
// part of its cost. Where the width changes, the waves part as the gas's mass flow and pressure must stay
// continuous. Strong waves outrun weak ones and steepen. A silencer's packing and a catalyst's honeycomb take
// the highs out of the moving part of each wave, never its steady pressure. At the ends the gas flows through
// valves, the throttle and the junctions into volumes as nozzles, solved together with the wave arriving there,
// and the open end reflects the low frequencies and radiates the rest.
//
// The waves are pressures about the outside air's, whose sum is the pressure in the pipe; the gas's mass flow
// is A (p+ - p-) / c. Each section has a temperature at its mean pressure, which the gas flowing in brings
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

        // Over the last step, as GasPipe's: the mass that left through each end (kg, out of the pipe is
        // positive), and the outside air pushed away through the end.
        double startMass() const { return m_startMass; }
        double endMass() const { return m_endMass; }
        double endDisplaced() const { return m_endDisplaced; }
        double startMassFlow() const { return m_startMassFlow; }
        double endMassFlow() const { return m_endMassFlow; }

        int sectionCount() const { return static_cast<int>(m_sections.size()); }
        // The pressure (Pa) and the mass flow towards the end (kg/s) at the start of a section, and the
        // pressure where the last one ends, as the waves stand.
        double pressureAt(int section) const;
        double flowAt(int section) const;
        double endPressure() const;
        double temperature(int section) const { return m_sections[section].temperature; }
        // The gas in the pipe (kg), from the waves in it: for tests.
        double totalMass() const;

        static double molarMass() { return GasPipe::molarMass(); }

    private:
        struct SectionState {
            double length = 0, area = 0;
            Kind kind = Kind::Plain;
            double packing = 0, packingArea = 0;
            double perimeter = 0, diameter = 0;
            // The gas's temperature, the wall's, and the mean of the mass flow through it (kg/s, towards the
            // end), which carries the sound with it and the heat to the walls.
            double temperature = 298.15, wall = 298.15, meanFlow = 0;
            // The speed of sound the delays follow, and the admittance A / c.
            double c = 345, admittance = 0;
            // The mean pressure of its waves (absolute), and (gamma - 1) / gamma, by which its gas warms as
            // they compress it: (p / mean)^kappa, or near enough 1 + kappa (p - mean) / mean.
            double pressure = 101325.0, kappa = 0.2857;
            // Summed over the steps since the temperatures were last worked out: the mass flow through its start
            // and its end (kg/s), and the gas that flowed in (kg) and that times its temperature, brought to
            // the section's mean pressure.
            double flowIn = 0, flowOut = 0, massIn = 0, heatIn = 0;
            // The lines of its forward and its backward wave in the bank.
            int forward = -1, backward = -1;
        };

        struct EndState {
            End end;
            // The face's pressure in the last step, where the next solve starts.
            double guess = 0;
            // Open: the reflection's low-pass, and the outflow's Mach number, smoothed.
            float lowPass = 0, lowPassCoefficient = 1;
            double mach = 0;
        };

        // The wave leaving into the pipe from an end, from the wave arriving there; and the mass flow into
        // the pipe (kg/s) and the pressure at the end (Pa, about the outside air's).
        float endWave(EndState &e, const SectionState &s, float arriving, double *flowIn, double *face) const;
        // The face's pressure at a restriction into a volume, solved with the wave arriving.
        double orifice(EndState &e, const SectionState &s, double k, float arriving) const;
        // One step's scattering of the waves arriving at every junction and end into those leaving.
        void scatter(const float *arriving, float *leaving);
        // The temperatures, the walls and the delays, every few steps.
        void settle(double dt, int steps);
        void reset();

        std::vector<SectionState> m_sections;
        EndState m_ends[2];
        double m_ambientPressure = 101325.0, m_ambientTemperature = 298.15;
        double m_initialPressure = 101325.0;
        double m_ambientDensity = 1.18;
        double m_heatTransfer = 1.0, m_outsideHeat = 30.0;
        double m_dt = 0;
        // Over the step, the mass and energy that left through each end.
        double m_leftMass[2] = { 0, 0 }, m_leftEnergy[2] = { 0, 0 };
        double m_startMass = 0, m_endMass = 0, m_endDisplaced = 0;
        double m_startMassFlow = 0, m_endMassFlow = 0;

        WaveguideBank *m_bank = nullptr;
        // The bank of step(), of this pipe alone.
        std::unique_ptr<WaveguideBank> m_ownBank;
};

// Steps many WaveguidePipes together, a step at a time: the lines of all their sections in one set of arrays,
// read, filtered and written in loops over all of them, and in between each pipe's junctions and ends.
class WaveguideBank {
    public:
        WaveguideBank();
        ~WaveguideBank();

        // Adds a pipe, initialised. The bank is laid out at the first run().
        void add(WaveguidePipe *pipe);
        int pipeCount() const { return static_cast<int>(m_pipes.size()); }

        // Steps every pipe added, each from what its prepare() set up; then each pipe's finish() hands what
        // crossed its ends to the volumes there. The step is the pipes' dt, the same for all.
        void run();

    private:
        friend class WaveguidePipe;

        void build(double dt);
        // Adds to every sample of a line, and to what its filters hold.
        void raise(int line, float by);

        std::vector<WaveguidePipe *> m_pipes;
        double m_dt = 0;
        int m_settleCount = 0;

        // Per line: where its samples start in m_buffer, the size of its ring (a power of two) less one, and
        // where it wrote last.
        std::vector<int> m_start, m_mask, m_write;
        std::vector<float> m_buffer;
        // Per line: its delay in steps now and the one it glides to, the steepening's shift, and how many
        // steps a pascal of the wave's moving part brings it sooner; and what sets that: the arriving wave
        // smoothed, and its slow mean.
        std::vector<float> m_delay, m_targetDelay, m_shift, m_samplesPerPascal, m_maxShift;
        std::vector<float> m_smoothed, m_mean;
        // Per line: the loss, two poles of low-pass and the share of the highs that passes them; their state.
        std::vector<float> m_lossCoefficient, m_lossShelf, m_low1, m_low2;
        // Per line: the wave arriving at its far end in this step, and the one leaving its near end.
        std::vector<float> m_arriving, m_leaving;
        // Per line: where it read in the last step, and the gas the read passed over and didn't give (or gave
        // twice), in steps' worth of pressure, still to give back.
        std::vector<float> m_lastPosition, m_debt;
        float m_smoothing = 1, m_meanCoefficient = 1, m_debtRate = 1;
        // How far the smoothed values move towards their target each step, or each time the temperatures are
        // worked out: the open ends' Mach number, the mean flow and the speed of sound.
        double m_machRate = 1, m_flowRate = 1, m_speedRate = 1;
};

#endif /* ATG_ENGINE_SIM_WAVEGUIDE_PIPE_H */
