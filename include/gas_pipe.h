#ifndef ATG_ENGINE_SIM_GAS_PIPE_H
#define ATG_ENGINE_SIM_GAS_PIPE_H

#include "gas_system.h"

#include <vector>

// Gas flowing along a pipe of changing width, in one dimension: the quasi-one-dimensional Euler
// equations solved by finite volumes (TENO6, the HLLC Riemann solver and classic fourth-order
// Runge-Kutta). Pressure waves travel, steepen, reflect off every change of width and off the open end, and carry the gas's heat with them,
// as they do in a real exhaust or intake. The walls take momentum (turbulent friction) and heat; the
// packing of a silencer breathes through its perforated core, and the honeycomb of a catalyst brakes the
// flow through its narrow channels.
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
            // Packed: the cross-section of the packing around the core, and how densely it is packed
            // (0 to 1; 0.5 is a typical silencer).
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

        // Over the last step: the mass that left through each end (kg, out of the pipe is positive), and
        // the moles that went into or out of the volumes there.
        double startMass() const { return m_startMass; }
        double endMass() const { return m_endMass; }
        // The mass flow leaving through the open end right now (kg/s): the sound it radiates is its rate
        // of change, 1/(4 pi r) d(mdot)/dt.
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
        Flux boundary(const End &end, const Primitive &inside, bool atStart) const;
        void junction(int face);
        Flux orifice(const End &end, const Primitive &w, double sign, double c) const;
        void smoothness(const double *p, const double *rho);
        void chooseStencils();
        void reconstruct(const double *v, double *toLeft, double *toRight);
        void substep(double dt);
        void rates();
        void walls(double dt);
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
        std::vector<double> m_packingConductance, m_packingVolume, m_packingMass;
        std::vector<double> m_honeycomb;
        // Per face (one more than cells): the area the flux passes through.
        std::vector<double> m_faceArea;

        // Per cell: the conserved amounts at the start of the step, the inverse of its area, and its area
        // divided by the length of a cell.
        std::vector<double> m_mass0, m_momentum0, m_energy0;
        std::vector<double> m_inverseArea, m_areaPerLength;
        // Per cell: its density, velocity and pressure (with Pad cells beyond each end) and speed of sound,
        // and those at its left and right face.
        std::vector<double> m_rho, m_u, m_p, m_cs;
        std::vector<double> m_lrho, m_lu, m_lp, m_rrho, m_ru, m_rp;
        // The faces where the width changes.
        std::vector<int> m_junctions;
        // Cells beyond each end, so that the stencils of the faces near the ends can read them.
        static constexpr int Pad = 3;
        // Per face, the linear weight of each of TENO6's four stencils seen from the cell before it and from
        // the cell after it, 0 for a stencil that leaves the pipe or crosses a change of width.
        std::vector<double> m_fromLeft[4], m_fromRight[4];
        // Per face, the weights of the stencils chosen, and of the cell's own value, from either side.
        std::vector<double> m_leftWeight[5], m_rightWeight[5];
        // What the smoothness of pressure and density is divided by: the squares of the outside air's.
        double m_pressureScale = 1, m_densityScale = 1;
        // Per cell: the smoothness of the stencils around it.
        std::vector<double> m_central, m_leftward, m_rightward, m_forward, m_backward;
        // The cells with packing, and the hydraulic diameter of every cell.
        std::vector<int> m_packed;
        std::vector<double> m_diameter;
        // Per cell: the rates of change of mass, momentum and energy.
        std::vector<double> m_dm, m_dp, m_de;
        // Per cell: the weighted sum of the rates of the Runge-Kutta stages so far.
        std::vector<double> m_sumMass, m_sumMomentum, m_sumEnergy;
        // The flux through each face (mass, momentum, energy) as the cell before it sees it, and as the cell
        // after it does: they differ only where the pipe changes its width.
        std::vector<double> m_fm, m_fp, m_fe, m_am, m_ap, m_ae;
        Flux m_startFlux = { 0, 0, 0 }, m_endFlux = { 0, 0, 0 };
        double m_maxSpeed = 0;
        // The speed through each end's restriction in the last step, where the next one starts looking.
        mutable double m_orificeGuess[2] = { 0, 0 };
        double m_wallTime = 0;
        double m_wallFollowTime = WallFollowTime;

        // The step prepare() set up: its length and its ends; and over it, the mass and energy that left the
        // pipe through each end, for finish().
        double m_dt = 0;
        End m_start, m_end;
        double m_leftMass[2] = { 0, 0 }, m_leftEnergy[2] = { 0, 0 };

        double m_startMass = 0, m_endMass = 0;
        double m_startMassFlow = 0, m_endMassFlow = 0;
};

#endif /* ATG_ENGINE_SIM_GAS_PIPE_H */
