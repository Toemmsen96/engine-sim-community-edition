#ifndef ATG_ENGINE_SIM_CHAMBER_FLOW_H
#define ATG_ENGINE_SIM_CHAMBER_FLOW_H

class CombustionChamber;
class ExhaustSystem;
class Intake;

// The gas flowing through a piston engine during one simulation step: from the plenums through the intake
// runners, cylinders and exhaust runners to the collectors. It is worked out for four cylinders at a time,
// side by side in vector registers.
namespace chamber_flow {
    struct Parameters {
        CombustionChamber *const *chambers;
        int chamberCount;
        ExhaustSystem *const *exhaustSystems;
        int exhaustSystemCount;
        Intake *const *intakes;
        int intakeCount;

        // The moles drawn into each intake are added to these.
        double *intakeStepFlow;

        double timestep;
        int fluidSteps;
    };

    // To be called after CombustionChamber::update.
    void simulate(const Parameters &params);
}

#endif /* ATG_ENGINE_SIM_CHAMBER_FLOW_H */
