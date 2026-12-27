#ifndef ATG_ENGINE_SIM_MECHANICAL_PARTS_H
#define ATG_ENGINE_SIM_MECHANICAL_PARTS_H

// What a script says about the parts that make an engine's mechanical noise (MechanicalNoise).
struct MechanicalParts {
    // Clearance between cam and valve (m): 0 for hydraulic lifters, which have none.
    double valveLash = 0.0;
    // Valves on each side of a cylinder.
    double valvesPerPort = 2;
    // What moves with each intake valve (kg): the valve, and of its bucket or rocker, pushrod and spring. 0 for what is
    // usual at the size of the bore.
    double valveMass = 0.0;
    // How stiff the way from the cam to the valve is (N/m): a bucket right under the cam about 2e7, rockers 1e7,
    // pushrods 7e6.
    double valvetrainStiffness = 1.5e7;
    // The needle of each cylinder's injector (kg): some 0.003 for a port injector. 0 for carburettors.
    double injectorNeedleMass = 0.003;
    // Between piston and bore (m).
    double pistonClearance = 5.0e-5;
    // The crank sprocket's teeth of a timing chain, or the crank gear's of gears up to the cams. 0 for a belt.
    double timingChainTeeth = 0.0;
    double timingGearTeeth = 0.0;
    // 1 for a roller chain, 0 for a silent one, whose links are teeth themselves.
    double timingChainRollers = 1.0;
    // How loud the alternator's fan is, 1 for a typical one.
    double accessoryVolume = 1.0;
    // Of a rotary's fixed gears, round which its rotors turn.
    double rotorGearTeeth = 34.0;
};

#endif /* ATG_ENGINE_SIM_MECHANICAL_PARTS_H */
