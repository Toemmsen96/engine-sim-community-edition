#include "../include/shaders.h"

namespace {
    ysMatrix orthographic(float width, float height) {
        // Everything lies within a few units of z = 0, 10 units from the camera.
        return ysMath::ScaleTransform(ysMath::LoadVector(2 / width, 2 / height, 0.001f));
    }
}

void Shaders::SetObjectTransform(const ysMatrix &mat) {
    m_transform = mat;
    m_engine->SetObject(m_transform, m_color);
}

void Shaders::SetBaseColor(const ysVector &color) {
    m_color = color;
    m_engine->SetObject(m_transform, m_color);
}

void Shaders::ResetBaseColor() {
    SetBaseColor(ysMath::Constants::One);
}

void Shaders::CalculateCamera(float width, float height, const Bounds &cameraBounds, float angle) {
    // Looking at the camera's position from the front, or from an angle around the vertical.
    dbasic::Stage &stage = m_engine->m_mainStage;
    stage.projection = orthographic(width, height);
    stage.view = ysMath::MatMult(
        ysMath::RotationTransform(ysMath::Constants::YAxis, -angle),
        ysMath::TranslationTransform(ysMath::Negate(m_cameraPosition)));
    stage.x = cameraBounds.left();
    stage.y = cameraBounds.bottom();
    stage.width = cameraBounds.width();
    stage.height = cameraBounds.height();
}

void Shaders::CalculateUiCamera(float screenWidth, float screenHeight) {
    dbasic::Stage &stage = m_engine->m_uiStage;
    stage.projection = orthographic(screenWidth, screenHeight);
    stage.view = ysMath::LoadIdentity();
    stage.width = screenWidth;
    stage.height = screenHeight;
}
