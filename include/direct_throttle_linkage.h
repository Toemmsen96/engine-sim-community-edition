#ifndef ATG_ENGINE_SIM_DIRECT_THROTTLE_LINKAGE_H
#define ATG_ENGINE_SIM_DIRECT_THROTTLE_LINKAGE_H

#include "throttle.h"

class DirectThrottleLinkage : public Throttle {
public:
    struct Parameters {
        double gamma;
    };

public:
    DirectThrottleLinkage();
    virtual ~DirectThrottleLinkage();

    void initialize(const Parameters &params);

    virtual void setSpeedControl(double s);
    virtual void update(double dt, Engine *engine);
    virtual double leverFor(double position) const;

protected:
    double m_gamma;
    // How far the plate is shut, where the lever wants it, and halfway between them: the plate has a mass and a
    // cable or a motor to move it.
    double m_throttlePosition;
    double m_target;
    double m_lever;
};

#endif /* ATG_ENGINE_SIM_DIRECT_THROTTLE_LINKAGE_H */
