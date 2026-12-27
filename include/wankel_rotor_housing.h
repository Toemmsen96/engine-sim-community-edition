#ifndef ATG_ENGINE_SIM_WANKEL_ROTOR_HOUSING_H
#define ATG_ENGINE_SIM_WANKEL_ROTOR_HOUSING_H

#include "part.h"

#include "function.h"
#include "gas_system.h"

class WankelRotor;

// Opening in the housing, of one of two kinds. A peripheral port lies in the housing wall between two angles, and its
// flow scales with how much of a chamber faces it: while an apex crosses it, it joins two chambers. A side port lies in
// a side plate, where the edge of the rotor's face uncovers and covers it, so it is open to one chamber at a time, between
// two angles of the eccentric shaft: it can open after the exhaust has almost closed, as no peripheral port can.
class WankelPeripheralPort : public Part {
    public:
        struct Parameters {
            double startAngle = 0;
            double endAngle = 0;
            Function *flowRate = nullptr;
            GasSystem *runner = nullptr;

            // A side port: when it opens after the intake's top dead centre and closes after the bottom one, over
            // what angle its edge is uncovered, and its flow constant when it is open.
            bool side = false;
            double opens = 0;
            double closes = 0;
            double ramp = 0;
            double sideFlowRate = 0;
        };

    public:
        WankelPeripheralPort();
        virtual ~WankelPeripheralPort();

        void initialize(const Parameters &params);

        inline double getStartAngle() const { return m_startAngle; }
        inline double getEndAngle() const { return m_endAngle; }
        inline Function *getFlowRate() const { return m_flowRate; }
        inline bool isSide() const { return m_side; }
        // A side port's flow constant at a shaft angle of 0 to 6 pi after the chamber's intake top dead centre.
        double sideFlowRate(double afterTdc) const;
        inline GasSystem *getRunner() const { return m_runner; }
        inline void getDirection(double *x, double *y) const { *x = m_dx; *y = m_dy; }

    protected:
        Function *m_flowRate;
        GasSystem *m_runner;
        double m_startAngle;
        double m_endAngle;
        double m_dx;
        double m_dy;

        bool m_side = false;
        double m_opens = 0;
        double m_closes = 0;
        double m_ramp = 0;
        double m_sideFlowRate = 0;
};

class WankelRotorHousing : public Part {
    public:
        struct Parameters {
            int portCount;
            WankelRotor *rotor;
        };

    public:
        WankelRotorHousing();
        virtual ~WankelRotorHousing();

        void initialize(const Parameters &params);
        virtual void destroy();

        void generateHousingProfile(int resolution);
        int findProfileSegment(double angle) const;
        void getProfilePoint(int i, double *x, double *y, double *angle) const;
        inline int getProfileSize() const { return m_profile.getSampleCount(); }
        inline const Function *getProfile() const { return &m_profile; }

        inline WankelRotor *getRotor() const { return m_rotor; }
        inline int getPortCount() const { return m_portCount; }
        inline WankelPeripheralPort *getPort(int i) const { return &m_ports[i]; }

    protected:
        WankelRotor *m_rotor;
        Function m_profile;
        WankelPeripheralPort *m_ports;
        int m_portCount;
};

#endif /* ATG_ENGINE_SIM_WANKEL_ROTOR_HOUSING_H */
