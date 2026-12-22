#ifndef ATG_ENGINE_SIM_APP_DELTA_H
#define ATG_ENGINE_SIM_APP_DELTA_H

// The part of the delta-studio engine (https://github.com/ange-yaghi/delta-studio, MIT licence) that the user
// interface uses, over SDL2 and OpenGL 3.3 so that it runs on Linux. Names and conventions are delta-studio's.

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <vector>

struct SDL_Window;
union SDL_Event;

struct ysVector2 {
    ysVector2(float x = 0, float y = 0) : x(x), y(y) { /* void */ }
    float x, y;
};

struct ysVector4 {
    ysVector4(float x = 0, float y = 0, float z = 0, float w = 0) : x(x), y(y), z(z), w(w) { /* void */ }
    float x, y, z, w;
};

typedef ysVector4 ysVector;

// Multiplied with column vectors.
struct ysMatrix {
    ysVector rows[4];
};

namespace ysMath {
    namespace Constants {
        inline const ysVector XAxis(1, 0, 0, 0);
        inline const ysVector YAxis(0, 1, 0, 0);
        inline const ysVector ZAxis(0, 0, 1, 0);
        inline const ysVector One(1, 1, 1, 1);
        constexpr float PI = 3.141592654f;
        constexpr float TWO_PI = 6.283185307f;
    }

    inline ysVector LoadScalar(float s) { return { s, s, s, s }; }
    inline ysVector LoadVector(float x = 0, float y = 0, float z = 0, float w = 0) { return { x, y, z, w }; }
    inline ysVector LoadVector(const ysVector &v) { return v; }
    inline ysVector4 GetVector4(const ysVector &v) { return v; }
    inline float GetScalar(const ysVector &v) { return v.x; }
    inline float GetX(const ysVector &v) { return v.x; }
    inline float GetY(const ysVector &v) { return v.y; }
    inline float GetZ(const ysVector &v) { return v.z; }
    inline float GetW(const ysVector &v) { return v.w; }

    inline ysVector Add(const ysVector &a, const ysVector &b) { return { a.x + b.x, a.y + b.y, a.z + b.z, a.w + b.w }; }
    inline ysVector Sub(const ysVector &a, const ysVector &b) { return { a.x - b.x, a.y - b.y, a.z - b.z, a.w - b.w }; }
    inline ysVector Mul(const ysVector &a, const ysVector &b) { return { a.x * b.x, a.y * b.y, a.z * b.z, a.w * b.w }; }
    inline ysVector Div(const ysVector &a, const ysVector &b) { return { a.x / b.x, a.y / b.y, a.z / b.z, a.w / b.w }; }
    inline ysVector Negate(const ysVector &a) { return { -a.x, -a.y, -a.z, -a.w }; }
    inline ysVector Dot(const ysVector &a, const ysVector &b) {
        return LoadScalar(a.x * b.x + a.y * b.y + a.z * b.z + a.w * b.w);
    }
    inline ysVector Cross(const ysVector &a, const ysVector &b) {
        return { a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x, 0 };
    }
    inline ysVector Magnitude(const ysVector &v) { return LoadScalar(std::sqrt(Dot(v, v).x)); }
    inline ysVector Normalize(const ysVector &v) { return Div(v, Magnitude(v)); }
    inline ysVector ExtendVector(const ysVector &v) { return { v.x, v.y, v.z, 1 }; }

    ysMatrix LoadIdentity();
    ysMatrix LoadMatrix(const ysVector &r0, const ysVector &r1, const ysVector &r2, const ysVector &r3);
    ysMatrix Transpose(const ysMatrix &m);
    ysVector MatMult(const ysMatrix &m, const ysVector &v);
    ysMatrix MatMult(const ysMatrix &a, const ysMatrix &b);
    ysMatrix TranslationTransform(const ysVector &t);
    ysMatrix ScaleTransform(const ysVector &s);
    ysMatrix RotationTransform(const ysVector &axis, float angle);
}

namespace ysColor {
    ysVector srgbiToLinear(int r, int g, int b);
    ysVector srgbiToLinear(unsigned int rgb);
    ysVector linearToSrgb(const ysVector &color);
}

namespace ysKey {
    enum class Code {
        A, B, C, D, E, F, G, H, I, M, N, Q, R, S, T, U, V, W, X, Y, Z,
        N1, N2, N3, N4, N5, F1, F2, F3, F4, Up, Down, Left, Right,
        Space, Shift, Tab, Return, Escape, OEM_Comma, Count
    };
}

namespace ysMouse {
    enum class Button { Left };
}

// A loop of 16-bit mono samples that the sound card plays round and round, like a DirectSound buffer. What
// has been played is silenced, so that a late frame leaves a gap instead of repeating old sound.
class ysAudioLoop {
    public:
        bool open(int sampleRate, int length);
        void close();
        void setPlaying(bool playing);
        // From here on samples can still be written before they are played.
        int getWritePosition() const;
        void write(int position, const int16_t *samples, int count);

    private:
        static void callback(void *self, uint8_t *stream, int bytes);
        unsigned int m_device = 0;
        std::vector<int16_t> m_samples;
        int m_position = 0;
        int m_block = 0;
};

namespace dbasic {
    struct Vertex {
        ysVector4 Pos;
        ysVector2 TexCoord;
        ysVector4 Normal;
    };

    typedef int StageEnableFlags;

    struct ModelAsset {
        int baseIndex = 0;
        int baseVertex = 0;
        int faceCount = 0;
    };

    // The models in a compiled delta-studio scene (.ysce).
    class AssetManager {
        public:
            bool LoadSceneFile(const std::string &path);
            ModelAsset *GetModelAsset(const std::string &name);

            std::vector<Vertex> m_vertices;
            std::vector<unsigned short> m_indices;

        private:
            std::map<std::string, ModelAsset> m_models;
            ModelAsset m_empty;
    };

    // What a stage draws with: the camera and the part of the window it covers, in pixels from the bottom left.
    struct Stage {
        ysMatrix view = ysMath::LoadIdentity();
        ysMatrix projection = ysMath::LoadIdentity();
        float x = 0, y = 0, width = 0, height = 0;
    };

    class DeltaEngine {
        public:
            static constexpr StageEnableFlags MainStage = 1;
            static constexpr StageEnableFlags UiStage = 2;

            // Returns an empty string, or what went wrong.
            std::string CreateGameWindow(const std::string &title, int width, int height, const std::string &fontPath);
            void Destroy();
            SDL_Window *GetWindow() const { return m_window; }
            void *GetContext() const { return m_context; }

            // Reads the window's events, each of which filter sees first.
            void StartFrame(void (*filter)(const SDL_Event &));
            // Draws everything queued since StartFrame; Present then shows it.
            void DrawFrame(const std::vector<Vertex> &models, const std::vector<unsigned short> &modelIndices,
                const Vertex *vertices, int vertexCount, const unsigned short *indices, int indexCount);
            void Present();
            void SetVsync(bool vsync);

            bool IsOpen() const { return m_open; }
            void KeepOpen() { m_open = true; }
            void ToggleFullscreen();
            bool IsFullscreen() const { return m_fullscreen; }

            // The part of the window left to the simulator's own interface: its width less a panel's.
            void SetPanelWidth(int width) { m_panelWidth = width; }
            int GetWindowWidth() const { return m_width; }
            int GetScreenWidth() const;
            int GetScreenHeight() const { return m_height; }

            // Set while something else is being typed into or pointed at.
            void SetInputBlocked(bool keyboard, bool mouse) { m_keyboardBlocked = keyboard; m_mouseBlocked = mouse; }
            bool IsKeyDown(ysKey::Code key) const;
            bool ProcessKeyDown(ysKey::Code key);
            bool ProcessMouseButtonDown(ysMouse::Button) { return m_mousePressed && !m_mouseBlocked; }
            bool ProcessMouseButtonUp(ysMouse::Button) { return m_mouseReleased; }
            void GetOsMousePos(int *x, int *y) const;
            // In Windows' units: 120 a notch.
            int GetMouseWheel() const { return m_wheel; }

            float GetFrameLength() const { return m_frameLength; }
            float GetAverageFramerate() const { return m_framerate; }

            void SetObject(const ysMatrix &transform, const ysVector &color) { m_transform = transform; m_color = color; }
            void DrawModel(StageEnableFlags flags, const ModelAsset *model, int layer);
            void DrawGeneric(StageEnableFlags flags, int baseIndex, int baseVertex, int faceCount, int layer);
            void DrawText(const std::string &s, float x, float y, float height, const ysVector &srgb);
            float TextWidth(const std::string &s, float height) const;

            Stage m_mainStage;
            Stage m_uiStage;
            ysVector m_clearColor;

        private:
            struct Call {
                ysMatrix transform;
                ysVector color;
                StageEnableFlags flags;
                int layer, baseIndex, baseVertex, faceCount;
                bool model;
            };
            struct TextVertex { float x, y, u, v, r, g, b, a; };
            struct Glyph { float x0, y0, x1, y1, u0, v0, u1, v1, advance; };

            const Glyph &glyph(char c) const;
            void drawStage(const Stage &stage, StageEnableFlags flags);

            SDL_Window *m_window = nullptr;
            void *m_context = nullptr;
            bool m_open = false;
            bool m_fullscreen = false;
            int m_width = 0, m_height = 0, m_panelWidth = 0;

            bool m_keyDown[(int)ysKey::Code::Count] = {};
            bool m_keyPressed[(int)ysKey::Code::Count] = {};
            bool m_keyboardBlocked = false, m_mouseBlocked = false;
            bool m_mousePressed = false, m_mouseReleased = false;
            int m_wheel = 0;

            uint64_t m_lastTime = 0;
            float m_frameLength = 1 / 60.0f;
            float m_framerate = 60.0f;

            ysMatrix m_transform = ysMath::LoadIdentity();
            ysVector m_color;
            std::vector<Call> m_calls;
            std::vector<TextVertex> m_text;
            std::vector<Glyph> m_glyphs;

            unsigned int m_program = 0, m_textProgram = 0, m_fontTexture = 0;
            unsigned int m_vertexArrays[3] = {}, m_vertexBuffers[3] = {}, m_indexBuffers[2] = {};
            bool m_modelsUploaded = false;
    };

    class TextRenderer {
        public:
            void SetEngine(DeltaEngine *engine) { m_engine = engine; }
            void SetColor(const ysVector &srgb) { m_color = srgb; }
            void RenderText(const std::string &s, float x, float y, float height) {
                m_engine->DrawText(s, x, y, height, m_color);
            }
            float CalculateWidth(const std::string &s, float height) const { return m_engine->TextWidth(s, height); }

        private:
            DeltaEngine *m_engine = nullptr;
            ysVector m_color = ysMath::Constants::One;
    };
}

#endif /* ATG_ENGINE_SIM_APP_DELTA_H */
