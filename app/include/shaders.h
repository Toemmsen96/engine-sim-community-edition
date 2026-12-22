#ifndef ATG_ENGINE_SIM_SHADERS_H
#define ATG_ENGINE_SIM_SHADERS_H

#include "delta.h"

#include "ui_math.h"

// The cameras, and the colour and place of what is drawn next.
class Shaders {
    public:
        void Initialize(dbasic::DeltaEngine *engine) { m_engine = engine; }

        void SetObjectTransform(const ysMatrix &mat);
        void SetBaseColor(const ysVector &color);
        void ResetBaseColor();

        dbasic::StageEnableFlags GetRegularFlags() const { return dbasic::DeltaEngine::MainStage; }
        dbasic::StageEnableFlags GetUiFlags() const { return dbasic::DeltaEngine::UiStage; }

        // The engine's camera, showing width by height units in cameraBounds (pixels).
        void CalculateCamera(float width, float height, const Bounds &cameraBounds, float angle = 0.0f);
        void CalculateUiCamera(float screenWidth, float screenHeight);

        void SetClearColor(const ysVector &col) { m_engine->m_clearColor = col; }

        ysVector m_cameraPosition;

    private:
        dbasic::DeltaEngine *m_engine = nullptr;
        ysMatrix m_transform = ysMath::LoadIdentity();
        ysVector m_color = ysMath::Constants::One;
};

#endif /* ATG_ENGINE_SIM_SHADERS_H */
