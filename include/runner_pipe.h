#ifndef ATG_ENGINE_SIM_RUNNER_PIPE_H
#define ATG_ENGINE_SIM_RUNNER_PIPE_H

#include "gas_pipe.h"
#include "waveguide_pipe.h"

#include <vector>

// One plain simulated pipe between two gas volumes, in the engine's pipe model (PipeModel): a runner or a primary.
// Lumped, it is none (isPiped), and whoever has it uses a GasSystem in its place.
class RunnerPipe {
    public:
        void initialize(
            PipeModel model, double length, double area, double wallTemperature, bool followsHotGas)
        {
            m_piped = model != PipeModel::Lumped;
            m_waved = model == PipeModel::Waveguide;
            if (m_waved) {
                WaveguidePipe::Section section;
                section.length = length;
                section.area = area;
                WaveguidePipe::Parameters params;
                params.sections = { section };
                params.temperature = 298.15;
                params.wallTemperature = wallTemperature;
                params.followsHotGas = followsHotGas;
                m_wave.initialize(params);
            }
            else if (m_piped) {
                GasPipe::Section section;
                section.length = length;
                section.area = area;
                GasPipe::Parameters params;
                params.sections = { section };
                params.cellLength = GasPipe::CellLength;
                params.temperature = 298.15;
                params.wallTemperature = wallTemperature;
                m_cells.initialize(params);
            }
        }

        bool isPiped() const { return m_piped; }
        // The Euler model's pipe, or null.
        GasPipe *cells() { return m_piped && !m_waved ? &m_cells : nullptr; }
        const GasPipe *cells() const { return m_piped && !m_waved ? &m_cells : nullptr; }

        void addTo(std::vector<GasPipe *> &pipes) { if (m_piped && !m_waved) pipes.push_back(&m_cells); }
        void addTo(WaveguideBank &bank) { if (m_waved) bank.add(&m_wave); }

        void prepare(double dt, const GasPipe::End &start, const GasPipe::End &end) {
            if (m_waved) m_wave.prepare(dt, start, end);
            else m_cells.prepare(dt, start, end);
        }
        // Steps it outside a simulation, which steps all of its pipes together.
        void runAlone() {
            if (m_waved) m_wave.runAlone();
            else m_cells.run();
        }
        void finish() {
            if (m_waved) m_wave.finish();
            else m_cells.finish();
        }

        // After finish(), in moles: what went out of the pipe at each end in the step, and what it holds.
        double outOfStart() const { return (m_waved ? m_wave.startMass() : m_cells.startMass()) / GasPipe::molarMass(); }
        double outOfEnd() const { return (m_waved ? m_wave.endMass() : m_cells.endMass()) / GasPipe::molarMass(); }
        double moles() const { return (m_waved ? m_wave.totalMass() : m_cells.totalMass()) / GasPipe::molarMass(); }
        double startTemperature() const { return m_waved ? m_wave.temperature(0) : m_cells.temperature(0); }

    private:
        GasPipe m_cells;
        WaveguidePipe m_wave;
        bool m_piped = false, m_waved = false;
};

#endif /* ATG_ENGINE_SIM_RUNNER_PIPE_H */
