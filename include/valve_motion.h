#ifndef ATG_ENGINE_SIM_VALVE_MOTION_H
#define ATG_ENGINE_SIM_VALVE_MOTION_H

#include "camshaft.h"

#include <cmath>
#include <vector>

// The valve lift that a cam's lobe asks for, against the cam's angle: the lobe's profile, and at each end the ramp
// that a real cam has and a script's profile leaves out. The ramp takes up the clearance (lash) at a small, even speed
// before the valve opens and lets it down after it: what it asks for goes down to -(ramp height), where the lobe is
// round. A smooth curve through the profile's samples: straight lines between them would strike the valve at each one.
class CamProfile {
    public:
        struct Motion {
            double lift = 0;    // m
            double speed = 0;   // m per radian of the cam
        };

        // slope is the ramp's, in m per radian of the cam.
        void initialize(const Camshaft &cam, double rampHeight, double rampSlope);

        // At an angle from the lobe's centre (rad), within half a turn.
        Motion at(double angle) const;
        double lowest() const { return -m_rampHeight; }

    private:
        static constexpr int Samples = 1440;

        double m_rampHeight = 0;
        double m_step = 0;
        std::vector<double> m_lift, m_slope;
};

// One valve and what moves it (bucket, rocker or pushrod), as a mass that a stiff valvetrain pushes open against its
// spring and that lands on a stiff seat. It opens with a blow when the cam has taken up the clearance, and closes with
// one when it meets its seat, each as hard as the cam's ramp was fast: that is the ticking of an engine, and it grows
// with the speed and the clearance. At high revs it leaves its cam and bounces, where a real one does.
//
// A hydraulic lifter has no clearance: oil holds it against the cam. Under the spring it yields a little, as the oil
// leaks out of it, and fills again once the valve is shut.
class ValveMotion {
    public:
        struct Parameters {
            double mass = 0.1;          // kg, of all that moves with the valve
            double stiffness = 1.5e7;   // N/m, of the valvetrain
            double seatStiffness = 1.0e8;
            double springPreload = 250; // N
            double springRate = 3.0e4;  // N/m
            double area = 0;            // m^2, of the head, which the gas presses on
            double lash = 0;            // m, 0 for a hydraulic lifter
            double ramp = 0;            // m, of the cam (CamProfile), which takes up the clearance
        };

        void initialize(const Parameters &params);

        // One step of dt with the cam's motion, in m and m/s, and the pressure in the cylinder over that in the port.
        // Gives the force that moves the valve (N), which its seat, spring and cam together put on the head.
        double step(const CamProfile::Motion &cam, double pressure, double dt);

        // At rest on its seat.
        bool isShut() const { return m_lift <= 0 && std::abs(m_speed) < 1e-5; }
        double gap() const { return m_gap; }
        double lift() const { return m_lift; }
        double speed() const { return m_speed; }
        // The force between the cam and what it pushes.
        double camForce() const { return m_camForce; }
        // How fast the valve was when it last met its seat (m/s).
        double seatingSpeed() const { return m_seatingSpeed; }

    private:
        // How far a lifter gives way under a force, as its oil leaks out (m/s for each N), and how fast it fills.
        static constexpr double LeakDown = 1.0e-6;
        static constexpr double Refill = 0.02;
        static constexpr double MostGap = 2.0e-4;

        Parameters m_params;
        double m_lift = 0, m_speed = 0, m_camForce = 0;
        double m_gap = 0;
        double m_seatDamping = 0, m_trainDamping = 0;
        double m_seatingSpeed = 0;
        bool m_started = false;
};

#endif /* ATG_ENGINE_SIM_VALVE_MOTION_H */
