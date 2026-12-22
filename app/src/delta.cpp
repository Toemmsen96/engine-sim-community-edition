#include "../include/delta.h"

#include <SDL.h>
#include <SDL_opengl.h>
#include <SDL_opengl_glext.h>

#include <algorithm>
#include <cstring>
#include <fstream>
#include <iterator>

#define STBRP_STATIC
#define STB_RECT_PACK_IMPLEMENTATION
#include "imgui/imstb_rectpack.h"
#define STBTT_STATIC
#define STB_TRUETYPE_IMPLEMENTATION
#include "imgui/imstb_truetype.h"

// OpenGL functions newer than 1.1 have to be asked for by name.
#define ATG_GL_FUNCTIONS(X) \
    X(PFNGLCREATESHADERPROC, CreateShader) X(PFNGLSHADERSOURCEPROC, ShaderSource) \
    X(PFNGLCOMPILESHADERPROC, CompileShader) X(PFNGLGETSHADERIVPROC, GetShaderiv) \
    X(PFNGLGETSHADERINFOLOGPROC, GetShaderInfoLog) X(PFNGLDELETESHADERPROC, DeleteShader) \
    X(PFNGLCREATEPROGRAMPROC, CreateProgram) X(PFNGLATTACHSHADERPROC, AttachShader) \
    X(PFNGLLINKPROGRAMPROC, LinkProgram) X(PFNGLGETPROGRAMIVPROC, GetProgramiv) X(PFNGLUSEPROGRAMPROC, UseProgram) \
    X(PFNGLDELETEPROGRAMPROC, DeleteProgram) X(PFNGLGETUNIFORMLOCATIONPROC, GetUniformLocation) \
    X(PFNGLUNIFORM4FVPROC, Uniform4fv) X(PFNGLUNIFORM2FPROC, Uniform2f) \
    X(PFNGLUNIFORMMATRIX4FVPROC, UniformMatrix4fv) \
    X(PFNGLGENVERTEXARRAYSPROC, GenVertexArrays) X(PFNGLBINDVERTEXARRAYPROC, BindVertexArray) \
    X(PFNGLDELETEVERTEXARRAYSPROC, DeleteVertexArrays) \
    X(PFNGLGENBUFFERSPROC, GenBuffers) X(PFNGLBINDBUFFERPROC, BindBuffer) X(PFNGLBUFFERDATAPROC, BufferData) \
    X(PFNGLDELETEBUFFERSPROC, DeleteBuffers) \
    X(PFNGLENABLEVERTEXATTRIBARRAYPROC, EnableVertexAttribArray) X(PFNGLVERTEXATTRIBPOINTERPROC, VertexAttribPointer) \
    X(PFNGLDRAWELEMENTSBASEVERTEXPROC, DrawElementsBaseVertex)

namespace {
#define X(type, name) type gl##name##_ = nullptr;
    ATG_GL_FUNCTIONS(X)
#undef X

    bool loadGl() {
        bool complete = true;
#define X(type, name) \
        gl##name##_ = reinterpret_cast<type>(SDL_GL_GetProcAddress("gl" #name)); \
        complete = complete && gl##name##_ != nullptr;
        ATG_GL_FUNCTIONS(X)
#undef X
        return complete;
    }

    const char *ObjectVertexShader = R"(#version 330 core
layout(location = 0) in vec4 position;
uniform mat4 transform, view, projection;
void main() { gl_Position = projection * (view * (transform * vec4(position.xyz, 1.0))); }
)";
    // Colours come in linear and go out as sRGB.
    const char *ObjectFragmentShader = R"(#version 330 core
uniform vec4 color;
out vec4 result;
float srgb(float u) { return u < 0.0031308 ? 12.92 * u : 1.055 * pow(u, 1.0 / 2.4) - 0.055; }
void main() { result = vec4(srgb(color.r), srgb(color.g), srgb(color.b), color.a); }
)";
    const char *TextVertexShader = R"(#version 330 core
layout(location = 0) in vec2 position;
layout(location = 1) in vec2 uv;
layout(location = 2) in vec4 color;
uniform vec2 screen;
out vec2 textureUv;
out vec4 textColor;
void main() { gl_Position = vec4(position * 2.0 / screen, 0.0, 1.0); textureUv = uv; textColor = color; }
)";
    const char *TextFragmentShader = R"(#version 330 core
uniform sampler2D font;
in vec2 textureUv;
in vec4 textColor;
out vec4 result;
void main() { result = vec4(textColor.rgb, textColor.a * texture(font, textureUv).r); }
)";

    GLuint buildProgram(const char *vertex, const char *fragment, std::string *error) {
        const GLuint program = glCreateProgram_();
        const GLenum types[] = { GL_VERTEX_SHADER, GL_FRAGMENT_SHADER };
        const char *sources[] = { vertex, fragment };
        for (int i = 0; i < 2; ++i) {
            const GLuint shader = glCreateShader_(types[i]);
            glShaderSource_(shader, 1, &sources[i], nullptr);
            glCompileShader_(shader);
            GLint ok = 0;
            glGetShaderiv_(shader, GL_COMPILE_STATUS, &ok);
            if (!ok) {
                char log[1024] = {};
                glGetShaderInfoLog_(shader, sizeof(log), nullptr, log);
                *error = std::string("Shader: ") + log;
            }

            glAttachShader_(program, shader);
            glDeleteShader_(shader);
        }

        glLinkProgram_(program);
        GLint ok = 0;
        glGetProgramiv_(program, GL_LINK_STATUS, &ok);
        if (!ok && error->empty()) *error = "Can't link a shader";
        return program;
    }

    int keyIndex(SDL_Keycode key) {
        using ysKey::Code;
        switch (key) {
#define K(name, code) case SDLK_##name: return (int)Code::code;
            K(a, A) K(b, B) K(c, C) K(d, D) K(e, E) K(f, F) K(g, G) K(h, H) K(i, I) K(m, M) K(n, N) K(q, Q)
            K(r, R) K(s, S) K(t, T) K(u, U) K(v, V) K(w, W) K(x, X) K(y, Y) K(z, Z)
            K(1, N1) K(2, N2) K(3, N3) K(4, N4) K(5, N5) K(F1, F1) K(F2, F2) K(F3, F3) K(F4, F4)
            K(UP, Up) K(DOWN, Down) K(LEFT, Left) K(RIGHT, Right) K(SPACE, Space) K(LSHIFT, Shift) K(RSHIFT, Shift)
            K(TAB, Tab) K(RETURN, Return) K(ESCAPE, Escape) K(COMMA, OEM_Comma)
#undef K
            default: return -1;
        }
    }

    float toLinear(int value) {
        const float u = value / 255.0f;
        return (u < 0.04045f) ? u / 12.92f : std::pow((u + 0.055f) / 1.055f, 2.4f);
    }

    float toSrgb(float u) {
        return (u < 0.0031308f) ? 12.92f * u : 1.055f * std::pow(u, 1 / 2.4f) - 0.055f;
    }
}

ysMatrix ysMath::LoadIdentity() {
    return { { { 1, 0, 0, 0 }, { 0, 1, 0, 0 }, { 0, 0, 1, 0 }, { 0, 0, 0, 1 } } };
}

ysMatrix ysMath::LoadMatrix(const ysVector &r0, const ysVector &r1, const ysVector &r2, const ysVector &r3) {
    return { { r0, r1, r2, r3 } };
}

ysMatrix ysMath::Transpose(const ysMatrix &m) {
    const ysVector *r = m.rows;
    return { {
        { r[0].x, r[1].x, r[2].x, r[3].x }, { r[0].y, r[1].y, r[2].y, r[3].y },
        { r[0].z, r[1].z, r[2].z, r[3].z }, { r[0].w, r[1].w, r[2].w, r[3].w } } };
}

ysVector ysMath::MatMult(const ysMatrix &m, const ysVector &v) {
    return { Dot(m.rows[0], v).x, Dot(m.rows[1], v).x, Dot(m.rows[2], v).x, Dot(m.rows[3], v).x };
}

ysMatrix ysMath::MatMult(const ysMatrix &a, const ysMatrix &b) {
    const ysMatrix columns = Transpose(b);
    ysMatrix r;
    for (int i = 0; i < 4; ++i) r.rows[i] = MatMult(columns, a.rows[i]);
    return r;
}

ysMatrix ysMath::TranslationTransform(const ysVector &t) {
    return { { { 1, 0, 0, t.x }, { 0, 1, 0, t.y }, { 0, 0, 1, t.z }, { 0, 0, 0, 1 } } };
}

ysMatrix ysMath::ScaleTransform(const ysVector &s) {
    return { { { s.x, 0, 0, 0 }, { 0, s.y, 0, 0 }, { 0, 0, s.z, 0 }, { 0, 0, 0, 1 } } };
}

ysMatrix ysMath::RotationTransform(const ysVector &axis, float angle) {
    const ysVector u = Normalize(axis);
    const float c = std::cos(angle), s = std::sin(angle), k = 1 - c;
    return { {
        { c + u.x * u.x * k, u.x * u.y * k - u.z * s, u.x * u.z * k + u.y * s, 0 },
        { u.y * u.x * k + u.z * s, c + u.y * u.y * k, u.y * u.z * k - u.x * s, 0 },
        { u.z * u.x * k - u.y * s, u.z * u.y * k + u.x * s, c + u.z * u.z * k, 0 },
        { 0, 0, 0, 1 } } };
}

ysVector ysColor::srgbiToLinear(int r, int g, int b) {
    return { toLinear(r), toLinear(g), toLinear(b), 1 };
}

ysVector ysColor::srgbiToLinear(unsigned int rgb) {
    return srgbiToLinear((rgb >> 16) & 0xFF, (rgb >> 8) & 0xFF, rgb & 0xFF);
}

ysVector ysColor::linearToSrgb(const ysVector &c) {
    return { toSrgb(c.x), toSrgb(c.y), toSrgb(c.z), c.w };
}

bool ysAudioLoop::open(int sampleRate, int length) {
    m_samples.assign(length, 0);
    m_position = 0;

    SDL_AudioSpec want = {}, have = {};
    want.freq = sampleRate;
    want.format = AUDIO_S16SYS;
    want.channels = 1;
    want.samples = 512;
    want.callback = callback;
    want.userdata = this;
    m_device = SDL_OpenAudioDevice(nullptr, 0, &want, &have, 0);
    m_block = have.samples;
    return m_device != 0;
}

void ysAudioLoop::close() {
    if (m_device != 0) SDL_CloseAudioDevice(m_device);
    m_device = 0;
}

void ysAudioLoop::setPlaying(bool playing) {
    if (m_device != 0) SDL_PauseAudioDevice(m_device, playing ? 0 : 1);
}

int ysAudioLoop::getWritePosition() const {
    SDL_LockAudioDevice(m_device);
    const int position = (m_position + m_block) % (int)m_samples.size();
    SDL_UnlockAudioDevice(m_device);
    return position;
}

void ysAudioLoop::write(int position, const int16_t *samples, int count) {
    SDL_LockAudioDevice(m_device);
    for (int i = 0; i < count; ++i) m_samples[(position + i) % m_samples.size()] = samples[i];
    SDL_UnlockAudioDevice(m_device);
}

void ysAudioLoop::callback(void *self, uint8_t *stream, int bytes) {
    ysAudioLoop *loop = static_cast<ysAudioLoop *>(self);
    int16_t *out = reinterpret_cast<int16_t *>(stream);
    for (int i = 0; i < bytes / 2; ++i) {
        out[i] = loop->m_samples[loop->m_position];
        loop->m_samples[loop->m_position] = 0;
        loop->m_position = (loop->m_position + 1) % (int)loop->m_samples.size();
    }
}

bool dbasic::AssetManager::LoadSceneFile(const std::string &path) {
    // As delta-studio writes it: how many objects there are, then for each this header and, if it is
    // geometry, its vertices and faces.
    struct Header {
        char name[64], material[64];
        int modelIndex, parentIndex, parentInstanceIndex, skeletonIndex, objectType;
        float position[3], orientationEuler[3], orientation[4], scale[3], minExtreme[3], maxExtreme[3];
        int uvChannels, vertices, faces, bones, maxBonesPerVertex;
        unsigned int flags;
        int vertexDataSize;
    };
    constexpr int Geometry = 0, Light = 7, LightSize = 36;

    std::ifstream file(path, std::ios::binary);
    int count = 0;
    file.read(reinterpret_cast<char *>(&count), sizeof(count));
    for (int i = 0; i < count && file; ++i) {
        Header h;
        file.read(reinterpret_cast<char *>(&h), sizeof(h));
        if (!file) return false;
        if (h.objectType == Light) file.ignore(LightSize);
        if (h.objectType != Geometry) continue;
        if (h.vertices < 0 || h.vertices > 65536 || h.faces < 0 || h.faces > 1000000 || h.bones != 0
            || h.vertexDataSize != h.vertices * (int)sizeof(Vertex))
        {
            return false;
        }

        ModelAsset model;
        model.baseIndex = (int)m_indices.size();
        model.baseVertex = (int)m_vertices.size();
        model.faceCount = h.faces;
        m_vertices.resize(m_vertices.size() + h.vertices);
        m_indices.resize(m_indices.size() + 3 * h.faces);
        file.read(reinterpret_cast<char *>(m_vertices.data() + model.baseVertex), h.vertexDataSize);
        file.read(reinterpret_cast<char *>(m_indices.data() + model.baseIndex), 3 * h.faces * sizeof(unsigned short));
        h.name[63] = 0;
        m_models[h.name] = model;
    }

    return (bool)file && count > 0;
}

dbasic::ModelAsset *dbasic::AssetManager::GetModelAsset(const std::string &name) {
    auto it = m_models.find(name);
    return (it != m_models.end()) ? &it->second : &m_empty;
}

std::string dbasic::DeltaEngine::CreateGameWindow(
    const std::string &title, int width, int height, const std::string &fontPath)
{
    // Ctrl+C in the terminal ends the program, rather than asking about unsaved changes in the window.
    SDL_SetHint(SDL_HINT_NO_SIGNAL_HANDLERS, "1");
    if (SDL_Init(SDL_INIT_VIDEO) != 0) return std::string("Can't start SDL: ") + SDL_GetError();
    SDL_InitSubSystem(SDL_INIT_AUDIO);  // without it, there is still a picture

    SDL_Rect usable;
    if (SDL_GetDisplayUsableBounds(0, &usable) == 0) {
        width = std::min(width, usable.w);
        height = std::min(height, usable.h);
    }

    SDL_GL_SetAttribute(SDL_GL_CONTEXT_MAJOR_VERSION, 3);
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_MINOR_VERSION, 3);
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_PROFILE_MASK, SDL_GL_CONTEXT_PROFILE_CORE);
    SDL_GL_SetAttribute(SDL_GL_DOUBLEBUFFER, 1);
    for (int samples = 4; samples >= 0 && m_context == nullptr; samples -= 4) {
        SDL_GL_SetAttribute(SDL_GL_MULTISAMPLEBUFFERS, samples > 0 ? 1 : 0);
        SDL_GL_SetAttribute(SDL_GL_MULTISAMPLESAMPLES, samples);
        if (m_window != nullptr) SDL_DestroyWindow(m_window);
        m_window = SDL_CreateWindow(title.c_str(), SDL_WINDOWPOS_CENTERED, SDL_WINDOWPOS_CENTERED, width, height,
            SDL_WINDOW_OPENGL | SDL_WINDOW_RESIZABLE);
        if (m_window != nullptr) m_context = SDL_GL_CreateContext(m_window);
    }

    if (m_context == nullptr) return std::string("Can't open an OpenGL 3.3 window: ") + SDL_GetError();
    if (!loadGl()) return "OpenGL 3.3 is incomplete";
    SDL_SetWindowMinimumSize(m_window, 960, 540);
    SetVsync(true);

    std::string error;
    m_program = buildProgram(ObjectVertexShader, ObjectFragmentShader, &error);
    m_textProgram = buildProgram(TextVertexShader, TextFragmentShader, &error);
    if (!error.empty()) return error;

    glGenVertexArrays_(3, m_vertexArrays);
    glGenBuffers_(3, m_vertexBuffers);
    glGenBuffers_(2, m_indexBuffers);
    for (int i = 0; i < 3; ++i) {
        glBindVertexArray_(m_vertexArrays[i]);
        glBindBuffer_(GL_ARRAY_BUFFER, m_vertexBuffers[i]);
        glEnableVertexAttribArray_(0);
        if (i < 2) {
            glBindBuffer_(GL_ELEMENT_ARRAY_BUFFER, m_indexBuffers[i]);
            glVertexAttribPointer_(0, 4, GL_FLOAT, GL_FALSE, sizeof(Vertex), nullptr);
        }
        else {
            const auto offset = [](size_t bytes) { return reinterpret_cast<const void *>(bytes); };
            glEnableVertexAttribArray_(1);
            glEnableVertexAttribArray_(2);
            glVertexAttribPointer_(0, 2, GL_FLOAT, GL_FALSE, sizeof(TextVertex), offset(0));
            glVertexAttribPointer_(1, 2, GL_FLOAT, GL_FALSE, sizeof(TextVertex), offset(offsetof(TextVertex, u)));
            glVertexAttribPointer_(2, 4, GL_FLOAT, GL_FALSE, sizeof(TextVertex), offset(offsetof(TextVertex, r)));
        }
    }

    std::ifstream fontFile(fontPath, std::ios::binary);
    const std::vector<unsigned char> font((std::istreambuf_iterator<char>(fontFile)), std::istreambuf_iterator<char>());
    if (font.empty()) return "Can't read " + fontPath;
    constexpr int Size = 1024;
    std::vector<unsigned char> bitmap(Size * Size);
    stbtt_packedchar packed[96];
    stbtt_pack_context pack;
    stbtt_PackBegin(&pack, bitmap.data(), Size, Size, 0, 16, nullptr);
    stbtt_PackFontRange(&pack, font.data(), 0, 64.0f, 32, 96, packed);
    stbtt_PackEnd(&pack);
    for (int i = 0; i < 96; ++i) {
        stbtt_aligned_quad q;
        float x = 0, y = 0;
        stbtt_GetPackedQuad(packed, Size, Size, i, &x, &y, &q, 1);
        m_glyphs.push_back({ q.x0 / 64, q.y0 / 64, q.x1 / 64, q.y1 / 64, q.s0, q.t0, q.s1, q.t1, x / 64 });
    }

    glGenTextures(1, &m_fontTexture);
    glBindTexture(GL_TEXTURE_2D, m_fontTexture);
    glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_R8, Size, Size, 0, GL_RED, GL_UNSIGNED_BYTE, bitmap.data());
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);

    SDL_GetWindowSize(m_window, &m_width, &m_height);
    m_lastTime = SDL_GetPerformanceCounter();
    m_open = true;
    return "";
}

void dbasic::DeltaEngine::Destroy() {
    if (m_context != nullptr) {
        glDeleteProgram_(m_program);
        glDeleteProgram_(m_textProgram);
        glDeleteVertexArrays_(3, m_vertexArrays);
        glDeleteBuffers_(3, m_vertexBuffers);
        glDeleteBuffers_(2, m_indexBuffers);
        glDeleteTextures(1, &m_fontTexture);
        SDL_GL_DeleteContext(m_context);
    }

    if (m_window != nullptr) SDL_DestroyWindow(m_window);
    m_context = nullptr;
    m_window = nullptr;
    SDL_Quit();
}

void dbasic::DeltaEngine::SetVsync(bool vsync) {
    if (!vsync || SDL_GL_SetSwapInterval(-1) != 0) SDL_GL_SetSwapInterval(vsync ? 1 : 0);
}

void dbasic::DeltaEngine::ToggleFullscreen() {
    m_fullscreen = !m_fullscreen;
    SDL_SetWindowFullscreen(m_window, m_fullscreen ? SDL_WINDOW_FULLSCREEN_DESKTOP : 0);
}

int dbasic::DeltaEngine::GetScreenWidth() const {
    return std::max(320, m_width - m_panelWidth);
}

void dbasic::DeltaEngine::StartFrame(void (*filter)(const SDL_Event &)) {
    const uint64_t now = SDL_GetPerformanceCounter();
    m_frameLength = (float)((double)(now - m_lastTime) / SDL_GetPerformanceFrequency());
    m_lastTime = now;
    if (m_frameLength > 0) {
        const float s = std::min(1.0f, m_frameLength / 0.5f);
        m_framerate = 1 / ((1 - s) / m_framerate + s * m_frameLength);
    }

    std::fill(std::begin(m_keyPressed), std::end(m_keyPressed), false);
    m_mousePressed = m_mouseReleased = false;
    m_calls.clear();
    m_text.clear();

    SDL_Event event;
    while (SDL_PollEvent(&event)) {
        filter(event);
        switch (event.type) {
            case SDL_QUIT:
                m_open = false;
                break;
            case SDL_KEYDOWN:
            case SDL_KEYUP: {
                // With Ctrl held a key is a shortcut of the panel's.
                const int key = keyIndex(event.key.keysym.sym);
                if (key < 0) break;
                const bool down = event.type == SDL_KEYDOWN && (event.key.keysym.mod & KMOD_CTRL) == 0;
                m_keyPressed[key] = m_keyPressed[key] || (down && event.key.repeat == 0);
                m_keyDown[key] = down;
                break;
            }
            case SDL_WINDOWEVENT:
                // Keys let go while another window has the keyboard are never reported.
                if (event.window.event == SDL_WINDOWEVENT_FOCUS_LOST) {
                    std::fill(std::begin(m_keyDown), std::end(m_keyDown), false);
                }
                break;
            case SDL_MOUSEBUTTONDOWN:
                if (event.button.button == SDL_BUTTON_LEFT) m_mousePressed = true;
                break;
            case SDL_MOUSEBUTTONUP:
                if (event.button.button == SDL_BUTTON_LEFT) m_mouseReleased = true;
                break;
            case SDL_MOUSEWHEEL:
                if (!m_mouseBlocked) m_wheel += (int)std::lround(120 * event.wheel.preciseY);
                break;
            default:
                break;
        }
    }

    SDL_GetWindowSize(m_window, &m_width, &m_height);
}

bool dbasic::DeltaEngine::IsKeyDown(ysKey::Code key) const {
    return m_keyDown[(int)key] && !m_keyboardBlocked;
}

bool dbasic::DeltaEngine::ProcessKeyDown(ysKey::Code key) {
    const bool pressed = m_keyPressed[(int)key] && !m_keyboardBlocked;
    m_keyPressed[(int)key] = false;
    return pressed;
}

void dbasic::DeltaEngine::GetOsMousePos(int *x, int *y) const {
    SDL_GetMouseState(x, y);
    *y = m_height - *y;
}

void dbasic::DeltaEngine::DrawModel(StageEnableFlags flags, const ModelAsset *model, int layer) {
    m_calls.push_back(
        { m_transform, m_color, flags, layer, model->baseIndex, model->baseVertex, model->faceCount, true });
}

void dbasic::DeltaEngine::DrawGeneric(StageEnableFlags flags, int baseIndex, int baseVertex, int faceCount, int layer) {
    m_calls.push_back({ m_transform, m_color, flags, layer, baseIndex, baseVertex, faceCount, false });
}

const dbasic::DeltaEngine::Glyph &dbasic::DeltaEngine::glyph(char c) const {
    const int i = (unsigned char)c - 32;
    return m_glyphs[(i >= 0 && i < (int)m_glyphs.size()) ? i : '?' - 32];
}

void dbasic::DeltaEngine::DrawText(const std::string &s, float x, float y, float height, const ysVector &c) {
    float penX = x, penY = y;
    for (char character : s) {
        if (character == '\n') {
            penX = x;
            penY -= height;
            continue;
        }

        const Glyph &g = glyph(character);
        const auto corner = [&](bool right, bool bottom) {
            m_text.push_back({
                penX + height * (right ? g.x1 : g.x0), penY - height * (bottom ? g.y1 : g.y0),
                right ? g.u1 : g.u0, bottom ? g.v1 : g.v0, c.x, c.y, c.z, c.w });
        };
        corner(false, false);
        corner(true, false);
        corner(true, true);
        corner(false, false);
        corner(true, true);
        corner(false, true);
        penX += g.advance * height;
    }
}

float dbasic::DeltaEngine::TextWidth(const std::string &s, float height) const {
    float width = 0;
    for (char c : s) width += glyph(c).advance * height;
    return width;
}

void dbasic::DeltaEngine::drawStage(const Stage &stage, StageEnableFlags flags) {
    glViewport((int)std::lround(stage.x), (int)std::lround(stage.y),
        (int)std::lround(stage.width), (int)std::lround(stage.height));
    glUseProgram_(m_program);
    // Rows here, columns there: GL_TRUE transposes.
    const auto setMatrix = [this](const char *name, const ysMatrix &m) {
        glUniformMatrix4fv_(glGetUniformLocation_(m_program, name), 1, GL_TRUE, &m.rows[0].x);
    };
    setMatrix("view", stage.view);
    setMatrix("projection", stage.projection);
    const GLint transform = glGetUniformLocation_(m_program, "transform");
    const GLint color = glGetUniformLocation_(m_program, "color");
    for (const Call &call : m_calls) {
        if ((call.flags & flags) == 0 || call.faceCount <= 0) continue;
        glBindVertexArray_(m_vertexArrays[call.model ? 0 : 1]);
        glUniformMatrix4fv_(transform, 1, GL_TRUE, &call.transform.rows[0].x);
        glUniform4fv_(color, 1, &call.color.x);
        glDrawElementsBaseVertex_(GL_TRIANGLES, 3 * call.faceCount, GL_UNSIGNED_SHORT,
            reinterpret_cast<const void *>(call.baseIndex * sizeof(unsigned short)), call.baseVertex);
    }
}

void dbasic::DeltaEngine::DrawFrame(const std::vector<Vertex> &models, const std::vector<unsigned short> &modelIndices,
    const Vertex *vertices, int vertexCount, const unsigned short *indices, int indexCount)
{
    const auto upload = [this](int i, const void *v, size_t vertexBytes, const void *e, size_t indexBytes, GLenum usage) {
        glBindVertexArray_(m_vertexArrays[i]);
        glBindBuffer_(GL_ARRAY_BUFFER, m_vertexBuffers[i]);
        glBufferData_(GL_ARRAY_BUFFER, vertexBytes, v, usage);
        if (e != nullptr) glBufferData_(GL_ELEMENT_ARRAY_BUFFER, indexBytes, e, usage);
    };
    if (!m_modelsUploaded) {
        upload(0, models.data(), models.size() * sizeof(Vertex),
            modelIndices.data(), modelIndices.size() * sizeof(unsigned short), GL_STATIC_DRAW);
        m_modelsUploaded = true;
    }
    upload(1, vertices, vertexCount * sizeof(Vertex), indices, indexCount * sizeof(unsigned short), GL_STREAM_DRAW);
    upload(2, m_text.data(), m_text.size() * sizeof(TextVertex), nullptr, 0, GL_STREAM_DRAW);

    glDisable(GL_DEPTH_TEST);
    glDisable(GL_CULL_FACE);
    glDisable(GL_SCISSOR_TEST);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    glClearColor(m_clearColor.x, m_clearColor.y, m_clearColor.z, 1);
    glClear(GL_COLOR_BUFFER_BIT);

    std::stable_sort(m_calls.begin(), m_calls.end(), [](const Call &a, const Call &b) { return a.layer < b.layer; });
    drawStage(m_mainStage, MainStage);
    drawStage(m_uiStage, UiStage);

    glUseProgram_(m_textProgram);
    glUniform2f_(glGetUniformLocation_(m_textProgram, "screen"), m_uiStage.width, m_uiStage.height);
    glBindTexture(GL_TEXTURE_2D, m_fontTexture);
    glBindVertexArray_(m_vertexArrays[2]);
    glDrawArrays(GL_TRIANGLES, 0, (GLsizei)m_text.size());
    glBindVertexArray_(0);
    glViewport(0, 0, m_width, m_height);
}

void dbasic::DeltaEngine::Present() {
    SDL_GL_SwapWindow(m_window);
}
