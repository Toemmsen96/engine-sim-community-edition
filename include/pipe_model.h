#ifndef ATG_ENGINE_SIM_PIPE_MODEL_H
#define ATG_ENGINE_SIM_PIPE_MODEL_H

#include <string>

// How an engine's pipes carry its gas and sound: the exhaust after the collector, the primaries, the intake
// runners and the intake's ducts. All three take the same pipes from the script, so that switching needs no
// other change.
enum class PipeModel {
    // The gas flows through them, simulated in one dimension (GasPipe). The default.
    Euler,
    // Pressure waves travel through them along delay lines, with the gas's flow at their ends.
    Waveguide,
    // The gas stays in lumped volumes, and the sound goes through filters (DuctFilter, ImpulseResponse).
    Lumped
};

namespace pipe_model {
    // The model of a name in an engine script ("euler", "waveguide" or "lumped"), or false if it is none.
    inline bool fromName(const std::string &name, PipeModel *model) {
        if (name == "euler") *model = PipeModel::Euler;
        else if (name == "waveguide") *model = PipeModel::Waveguide;
        else if (name == "lumped") *model = PipeModel::Lumped;
        else return false;
        return true;
    }

    inline const char *name(PipeModel model) {
        switch (model) {
            case PipeModel::Waveguide: return "waveguide";
            case PipeModel::Lumped: return "lumped";
            default: return "euler";
        }
    }
}

#endif /* ATG_ENGINE_SIM_PIPE_MODEL_H */
