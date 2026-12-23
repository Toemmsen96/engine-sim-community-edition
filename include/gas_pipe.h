#ifndef ATG_ENGINE_SIM_GAS_PIPE_H
#define ATG_ENGINE_SIM_GAS_PIPE_H

#include "gas_system.h"

#include <vector>

// Gas flowing along a pipe of changing width, in one dimension: the quasi-one-dimensional Euler
// equations solved by finite volumes (TENO6, the HLLC Riemann solver and classic fourth-order
// Runge-Kutta). Pressure waves travel, steepen, reflect off every change of width and off the open end, and carry the gas's heat with them,
// as they do in a real exhaust or intake. The walls take momentum (turbulent friction) and heat; the
// packing of a silencer breathes through its perforated core, in layers from the core outwards, so that it
// damps high frequencies more than low ones, and the honeycomb of a catalyst brakes the flow through its
// narrow channels.
//
// The gas is engine-sim's: one molar mass, and a heat capacity that rises with temperature (GasSystem),
// so it hands over to the lumped volumes at its ends without a jump.
class GasPipe {
    friend class GasPipeBatch;

    public:
        enum class Kind {
            Plain,
            // A perforated core with packing around it (a straight-through silencer or resonator).
            Packed,
            // A catalyst's honeycomb: many narrow channels in which the flow is laminar.
            Honeycomb
        };

        struct Section {
            double length = 0;
            // The cross-section inside the walls (for a honeycomb, of its whole face).
            double area = 0;
            Kind kind = Kind::Plain;
            // Packed: the cross-section of the packing around the core, and how densely it is packed (0 to 1,
            // where 1 is as dense as silencers are packed and 0.3 a light packing).
            double packingArea = 0;
            double packing = 0;
            // Honeycomb: the width of its channels.
            double channelDiameter = 0;
        };

        // What an end of the pipe opens into.
        struct End {
            enum class Type { Closed, Open, Volume, Orifice };
            Type type = Type::Closed;
            // Volume and Orifice: the lumped gas on the other side.
            GasSystem *volume = nullptr;
            // Orifice: its flow constant (as GasSystem::flow takes it).
            double flowK = 0;
            // The mix the gas has when it flows out of the pipe into the volume.
            GasSystem::Mix mix = { 0.0, 1.0, 0.0 };

            // The volume as it stood when the step began, filled in by prepare(): the step works from these
            // alone, so that the pipes of an engine can be stepped together, in any order.
            double pressure = 0, temperature = 0, gamma = 0, enthalpyPerMol = 0;
        };

        // The packing around a perforated core, in this many layers from the core outwards. Sound reaches
        // only a little way into it at high frequencies, where the gas in the first layers can't follow
        // the core's pressure fast enough and flows back and forth through the fibre, and the whole depth
        // at low ones, which only fill and empty it: so it damps the rasp much more than the note.
        static constexpr int PackingLayers = 4;

        // A packed section's layers, per metre of pipe: the resistance and inertance of the way into each
        // (from the core, or the layer inside it), and its gas's volume.
        static void packingLayers(const Section &s, double *resistance, double *inertance, double *volume);
        // What the packing's resistance is multiplied by, for gas of this temperature (K) and density.
        static double packingScale(double temperature, double density);
        // The gas flowing from the core into the packing and through its layers over dt (see gas_pipe.cpp).
        static double packingFlow(
            double *layers, double *flows, const double *resistance, const double *inertance, const double *volume,
            double pressure, double perCoreMass, double perMass, double scale, double dt);

        struct Parameters {
            std::vector<Section> sections;
            double cellLength = 0.01;
            double pressure = 101325.0;
            double temperature = 298.15;
            // The walls' temperature at the start. Then each part of the wall settles where the heat it takes
            // from the gas inside equals what the air outside takes from it.
            double wallTemperature = 298.15;
            // Scales the heat exchange with the gas inside: 1 for bare steel, 0 for none.
            double heatTransfer = 1.0;
            // What the air under a moving car and radiation take from the outside of the wall (W/(m^2 K)).
            double outsideHeat = 30.0;
            double ambientPressure = 101325.0;
            double ambientTemperature = 298.15;
        };

    public:
        void initialize(const Parameters &params);

        // Advances the gas by dt, in as many smaller steps as the speed of its waves needs. start is
        // the first section's end, end the last's. The same as prepare(), run() and finish().
        void step(double dt, End start, End end);

        // A step in three parts: prepare() notes the ends and the volumes there as they stand, run() moves
        // the gas, and finish() hands what crossed the ends to the volumes.
        void prepare(double dt, const End &start, const End &end);
        void run();
        void finish();

        // run() in parts, so that threads can share a pipe: beginRun(), then for each of substeps() steps s,
        // stage(k, from, to) for k from 0 to 3 and endSubstep(s, from, to), on ranges of cells that together
        // cover the pipe, then endRun() with the largest of what endSubstep() gave (or -1 if none gave one).
        // A range may start a stage once the ranges beside it have finished the stage before, the last
        // stage of a step with its endSubstep().
        void beginRun();
        int substeps() const { return m_steps; }
        void stage(int k, int from, int to);
        double endSubstep(int s, int from, int to);
        void endRun(double fastest);
        // The cells a stage does at once.
        static constexpr int Block = 64;
        static constexpr int MaxSubsteps = 64;

        // Over the last step: the mass that left through each end (kg, out of the pipe is positive), and
        // the moles that went into or out of the volumes there.
        double startMass() const { return m_startMass; }
        double endMass() const { return m_endMass; }
        // The outside air pushed away by what left through the end over the step (kg): its volume times the
        // outside air's density. This, not the mass, is what radiates sound: hot gas and cold air that leave
        // at the same speed push the air outside alike.
        double endDisplaced() const { return m_endDisplaced; }
        // The mass flow leaving through the end right now (kg/s).
        double endMassFlow() const { return m_endMassFlow; }
        double startMassFlow() const { return m_startMassFlow; }

        int cellCount() const { return static_cast<int>(m_area.size()); }
        double cellLength() const { return m_dx; }
        double pressure(int cell) const;
        double temperature(int cell) const;
        double velocity(int cell) const;
        double totalMass() const;
        double totalEnergy() const;

        // How long the walls take to follow the heat the gas gives them, in s: they follow the mean over
        // several cycles, not each pulse. Where they settle does not depend on it, so a renderer may shorten
        // it while the engine settles, and set it back before it records.
        static constexpr double WallFollowTime = 0.3;

        // The length of the cells of the engines' pipes, in m. At engine-sim's fluid rate of 80 kHz, TENO6
        // loses 0.4 dB of a wave of 6 kHz in hot gas over a 3.6 m tailpipe of them, and 1.9 dB at 8 kHz.
        // Shorter cells still add treble at full load, where the fronts steepen into shocks two cells wide.
        static constexpr double CellLength = 0.01;
        void setWallFollowTime(double seconds) { m_wallFollowTime = seconds; }

        double wallTemperature(int cell) const;
        // Puts gas of this pressure, temperature and velocity into one cell (for tests).
        void setState(int cell, double pressure, double temperature, double velocity);

        static double molarMass();

    private:
        struct Primitive {
            double rho, u, p, gamma;
        };
        struct Flux {
            double mass, momentum, energy;
        };

        Primitive primitive(int i) const;
        static double energyPerVolume(double rho, double u, double p, double gamma);
        static Primitive fromConserved(double rho, double momentum, double energy);
        static Flux hllc(const Primitive &l, const Primitive &r, double cl, double cr);
        void radiate(const Primitive &inside, bool atStart);
        Flux boundary(const End &end, const Primitive &inside, bool atStart) const;
        Flux orifice(const End &end, const Primitive &w, double sign, double c) const;
        void blockStage(int k, int a, int b);
        double walls(double dt, int from, int to);
        void packing(double dt, int from, int to);
        double packingTemperature(int cell, double core) const;
        void exchange(const End &end, double mass, double energy);

        double m_dx = 0.01;
        double m_heatTransfer = 1.0;
        double m_ambientPressure = 101325.0;
        double m_ambientTemperature = 298.15;

        // Per cell: the conserved amounts per metre of pipe (mass, momentum, energy), its area and
        // perimeter, and what its section is.
        std::vector<double> m_mass, m_momentum, m_energy;
        std::vector<double> m_area, m_perimeter;
        // The walls: the heat the air outside takes per metre and kelvin, and the mean of what the gas gives
        // per metre and kelvin, and of that times its temperature.
        std::vector<double> m_outsideHeat, m_insideHeat, m_insideHeatTemperature;
        std::vector<Kind> m_kind;
        // Per cell and layer (PackingLayers of each cell together), for the link into the layer from the one
        // inside it (the first from the core, through the perforations): its resistance in pascal per kg/s
        // per metre of pipe, for a density of 1 and the viscosity of cold air, and its inertance in pascal
        // per kg/s^2 per metre; and for the layer itself: its volume per metre, the mass of gas in it per
        // metre, and the mass flowing into it per second and metre.
        std::vector<double> m_packingResistance, m_packingInertance, m_packingVolume, m_packingMass, m_packingFlow;
        std::vector<double> m_honeycomb;
        // Per face (one more than cells): the area the flux passes through.
        std::vector<double> m_faceArea;

        // Per cell: the inverse of its area, and its area divided by the length of a cell.
        std::vector<double> m_inverseArea, m_areaPerLength;
        // Per cell: the gas of the Runge-Kutta stages, in two buffers that take turns, and the speed of the
        // fastest wave when the walls last acted.
        std::vector<double> m_stageMass[2], m_stageMomentum[2], m_stageEnergy[2];
        std::vector<double> m_waveSpeed;
        // The faces where the width changes.
        std::vector<int> m_junctions;
        // Cells beyond each end, so that the stencils of the faces near the ends can read them.
        static constexpr int Pad = 3;
        // Per face, the linear weight of each of TENO6's four stencils seen from the cell before it and from
        // the cell after it, 0 for a stencil that leaves the pipe or crosses a change of width.
        // The gas's viscosity (Pa s) when the walls last acted, for the flow through the packing.
        std::vector<double> m_viscosity;
        std::vector<float> m_fromLeft[4], m_fromRight[4];
        // What the smoothness of pressure and density is divided by: the squares of the outside air's.
        double m_pressureScale = 1, m_densityScale = 1;
        // The cells with packing, and the hydraulic diameter of every cell.
        std::vector<int> m_packed;
        std::vector<double> m_diameter;
        // Per cell: the weighted sum of the rates of the Runge-Kutta stages so far.
        std::vector<double> m_sumMass, m_sumMomentum, m_sumEnergy;
        // The flux through each end in the stage, and their and the displaced air's weighted sums over the
        // stages of the step.
        Flux m_startFlux = { 0, 0, 0 }, m_endFlux = { 0, 0, 0 };
        Flux m_first = { 0, 0, 0 }, m_last = { 0, 0, 0 };
        double m_displaced = 0;
        // The run's steps, their length, and for each the time the walls act for after it (0 if they don't).
        int m_steps = 1;
        double m_h = 0;
        double m_wallStep[MaxSubsteps] = {};
        double m_maxSpeed = 0;
        // The speed through each end's restriction in the last step, where the next one starts looking.
        mutable double m_orificeGuess[2] = { 0, 0 };
        // At each open end, the speed out of it through a low-pass, and what the outside air's pressure is raised by there
        // as short waves leave (Pa).
        double m_openSpeed[2] = { 0, 0 }, m_radiated[2] = { 0, 0 };
        double m_wallTime = 0;
        double m_wallFollowTime = WallFollowTime;

        // The step prepare() set up: its length and its ends; and over it, the mass and energy that left the
        // pipe through each end, for finish().
        double m_dt = 0;
        End m_start, m_end;
        double m_leftMass[2] = { 0, 0 }, m_leftEnergy[2] = { 0, 0 };

        double m_startMass = 0, m_endMass = 0, m_endDisplaced = 0;
        double m_startMassFlow = 0, m_endMassFlow = 0;
};

#endif /* ATG_ENGINE_SIM_GAS_PIPE_H */
