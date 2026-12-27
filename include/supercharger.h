#ifndef ATG_ENGINE_SIM_SUPERCHARGER_H
#define ATG_ENGINE_SIM_SUPERCHARGER_H

#include "gas_system.h"
#include "hose.h"

#include <vector>

// A Roots supercharger, driven by the crank. Its two rotors carry the air round in pockets between their lobes and the
// housing. A pocket is still at the pressure of the inlet when its lobe lets it open to the outlet, so the charge first
// rushes back into it and is then pushed out with it. That happens for every pocket, several times in each turn, and is
// the whine: louder the more boost there is, and gone when the bypass is open. The work that the pockets take is what the
// crank has to give.
class Supercharger {
    public:
        struct Parameters {
            // In one turn of its rotors (m^3), and the turns of these for one of the crank.
            double displacement = 1.5e-3;
            double driveRatio = 2.0;
            // Of each of the two rotors.
            int lobes = 3;
            // How much of a turn a pocket takes to open: rotors with a twist open it slowly, straight ones at once.
            double opening = 0.08;
            // The gaps past the rotors (m^2), and the friction of its bearings, gears and belt (N m at the rotors).
            double leakage = 4.0e-5;
            double friction = 0.8;
            // Of the rubber in the duct behind it (m), or 0 if it sits right on the manifold.
            double hoseDiameter = 0.0, hoseLength = 0.04;
        };

        struct Gas {
            GasSystem *inlet = nullptr, *charge = nullptr;
            GasSystem::Mix mix;
            double intercooler = 0;
        };

        void initialize(const Parameters &params);
        // `speed` is the crank's (rad/s). Gives the torque that this takes from the crank (N m).
        double step(const Gas &gas, double speed, double dt);

        // Into the charge, evened out over some turns (kg/s).
        double airFlow() const { return m_airFlow; }
        double takeSound() { return m_hose.takeSound(); }
        const Parameters &parameters() const { return m_params; }

        // How full a pocket is at this share of its turn. All of them together take in and give out the same at any
        // time, as rotors with a twist nearly do.
        double fillingOf(double turn) const;

    private:
        double pocketVolume(double turn) const;

        Parameters m_params;
        std::vector<GasSystem> m_pockets;
        Hose m_hose;
        double m_turn = 0;
        // Pressed out where the lobes mesh, on its way into the charge (mol, J).
        double m_restMoles = 0, m_restEnergy = 0;
        double m_airFlow = 0;
};

#endif /* ATG_ENGINE_SIM_SUPERCHARGER_H */
