#include "../include/engine_document.h"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>

namespace {
    struct Token {
        enum class Type { Word, Number, Symbol } type;
        size_t begin, end;
    };

    // The script's words, numbers and symbols, without its comments and strings.
    std::vector<Token> tokenize(const std::string &s) {
        std::vector<Token> tokens;
        const auto isWord = [](char c) { return std::isalnum((unsigned char)c) || c == '_'; };
        const auto isDigit = [](char c) { return std::isdigit((unsigned char)c) != 0; };
        size_t i = 0;
        while (i < s.size()) {
            const size_t begin = i;
            if (s.compare(i, 2, "//") == 0) {
                i = std::min(s.find('\n', i), s.size());
            }
            else if (s.compare(i, 2, "/*") == 0) {
                const size_t end = s.find("*/", i + 2);
                i = (end == std::string::npos) ? s.size() : end + 2;
            }
            else if (s[i] == '"') {
                for (++i; i < s.size() && s[i] != '"'; ++i) if (s[i] == '\\') ++i;
                i = std::min(i + 1, s.size());
                tokens.push_back({ Token::Type::Symbol, begin, i });
            }
            else if (isDigit(s[i]) || (s[i] == '.' && i + 1 < s.size() && isDigit(s[i + 1]))) {
                while (i < s.size() && (isWord(s[i]) || s[i] == '.'
                    || ((s[i] == '-' || s[i] == '+') && (s[i - 1] == 'e' || s[i - 1] == 'E')))) ++i;
                tokens.push_back({ Token::Type::Number, begin, i });
            }
            else if (isWord(s[i])) {
                while (i < s.size() && isWord(s[i])) ++i;
                tokens.push_back({ Token::Type::Word, begin, i });
            }
            else {
                ++i;
                if (!std::isspace((unsigned char)s[begin])) tokens.push_back({ Token::Type::Symbol, begin, i });
            }
        }

        return tokens;
    }

    // A node made in the script: "type name(...)" or "type(...)".
    struct Call {
        std::string type, name;
        int open, close;    // the tokens of its brackets
        int parent;         // the call it is made in, or -1
    };

    struct Script {
        explicit Script(const std::string &text) : text(text), tokens(tokenize(text)) {
            std::vector<int> open;
            for (int i = 0; i < (int)tokens.size(); ++i) {
                if (is(i, "(")) {
                    Call call{ "", "", i, (int)tokens.size(), open.empty() ? -1 : open.back() };
                    if (isWord(i - 1)) {
                        call.type = word(i - 1);
                        if (isWord(i - 2) && word(i - 2) != "node") {
                            call.name = call.type;
                            call.type = word(i - 2);
                        }
                    }
                    open.push_back((int)calls.size());
                    calls.push_back(call);
                }
                else if (is(i, ")") && !open.empty()) {
                    calls[open.back()].close = i;
                    open.pop_back();
                }
            }
        }

        bool is(int i, const char *symbol) const { return i >= 0 && i < (int)tokens.size() && word(i) == symbol; }
        bool isWord(int i) const {
            return i >= 0 && i < (int)tokens.size() && tokens[i].type == Token::Type::Word;
        }
        std::string word(int i) const { return text.substr(tokens[i].begin, tokens[i].end - tokens[i].begin); }

        // The first token of the argument with this name, or -1.
        int findArgument(const Call &call, const std::string &name) const {
            int depth = 0;
            for (int i = call.open + 1; i < call.close; ++i) {
                if (is(i, "(")) ++depth;
                else if (is(i, ")")) --depth;
                else if (depth == 0 && word(i) == name && is(i + 1, ":")) return i + 2;
            }

            return -1;
        }

        // One past the last token of the argument that starts with this one.
        int argumentEnd(const Call &call, int i) const {
            int depth = 0;
            for (; i < call.close; ++i) {
                if (is(i, "(")) ++depth;
                else if (is(i, ")")) --depth;
                else if (depth == 0 && is(i, ",")) break;
            }

            return i;
        }

        const std::string &text;
        std::vector<Token> tokens;
        std::vector<Call> calls;
    };

    double toNumber(const std::string &s) {
        double value = 0;
        const char *begin = s.c_str();
        std::from_chars(begin, begin + s.size(), value);  // unlike strtod, whatever the language settings
        return value;
    }

    std::string read(const std::string &path) {
        std::ifstream file(path, std::ios::binary);
        return std::string((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
    }

    long long fileTime(const std::string &path) {
        std::error_code error;
        const auto time = std::filesystem::last_write_time(path, error);
        return error ? 0 : (long long)time.time_since_epoch().count();
    }
}

bool EngineDocument::open(const std::string &path) {
    std::error_code error;
    if (!std::filesystem::is_regular_file(path, error)) return false;
    m_path = path;
    m_fileTime = fileTime(path);
    m_text = m_saved = m_untouched = read(path);
    m_history = { m_text };
    m_historyIndex = 0;
    parse(false);
    return true;
}

bool EngineDocument::save(const std::string &path) {
    // Beside it first, so that a full disk doesn't cost what was there.
    const std::string temporary = path + ".tmp";
    {
        std::ofstream file(temporary, std::ios::binary);
        file << m_text;
        file.close();
        if (!file) return false;
    }

    std::error_code error;
    std::filesystem::rename(temporary, path, error);
    if (error) {
        std::filesystem::remove(temporary, error);
        return false;
    }

    m_path = path;
    m_fileTime = fileTime(path);
    m_saved = m_untouched = m_text;
    return true;
}

void EngineDocument::setUntouched() {
    m_untouched = m_text;
    m_history = { m_text };
    m_historyIndex = 0;
}

bool EngineDocument::hasChangedOnDisk() const {
    const long long time = fileTime(m_path);
    return time != 0 && time != m_fileTime;
}

std::string EngineDocument::getName() const {
    return std::filesystem::path(m_path).stem().string();
}

void EngineDocument::setText(const std::string &text) {
    m_text = text;
    parse(false);
}

void EngineDocument::setParameter(int index, double value) {
    const Parameter &p = m_parameters[index];
    if (p.integer) value = std::round(value);

    char buffer[64];
    const auto end = std::to_chars(buffer, buffer + sizeof(buffer), value, std::chars_format::general, 6).ptr;
    std::string literal(buffer, end);
    // The language has no exponents, and tells 1 from 1.0.
    if (literal.find('e') != std::string::npos) {
        literal.assign(buffer, std::to_chars(buffer, buffer + sizeof(buffer), value, std::chars_format::fixed, 9).ptr);
    }
    const bool decimal = m_text.substr(p.begin, p.end - p.begin).find('.') != std::string::npos;
    if (decimal && literal.find('.') == std::string::npos) literal += ".0";

    m_text.replace(p.begin, p.end - p.begin, literal);
    parse(true);
}

void EngineDocument::commit() {
    if (m_history[m_historyIndex] == m_text) return;
    m_history.resize(m_historyIndex + 1);
    m_history.push_back(m_text);
    if (m_history.size() > 200) m_history.erase(m_history.begin());
    m_historyIndex = (int)m_history.size() - 1;
}

void EngineDocument::undo() {
    commit();
    if (canUndo()) restore(m_historyIndex - 1);
}

void EngineDocument::redo() {
    if (canRedo()) restore(m_historyIndex + 1);
}

void EngineDocument::restore(int index) {
    m_historyIndex = index;
    m_text = m_history[index];
    parse(true);
}

void EngineDocument::parse(bool keepBases) {
    const std::vector<Parameter> old = std::move(m_parameters);
    m_parameters.clear();

    const Script script(m_text);
    std::string node;
    int call = -1, nextCall = 0;
    for (int i = 0; i < (int)script.tokens.size(); ++i) {
        if (script.is(i, "(")) call = nextCall++;
        else if (script.is(i, ")") && call >= 0) call = script.calls[call].parent;
        else if (script.is(i, "node") && script.isWord(i + 1)) node = script.word(i + 1);

        if (script.tokens[i].type != Token::Type::Number) continue;
        const bool negative = script.is(i - 1, "-");
        const int before = negative ? i - 2 : i - 1;

        Parameter p;
        if (script.is(before, ":") && script.isWord(before - 1)) {
            p.name = script.word(before - 1);
            p.group = "node " + node;
            // An unnamed node within a call belongs to what it is made for.
            for (int c = call; c >= 0; c = script.calls[c].parent) {
                const Call &owner = script.calls[c];
                if (owner.type.empty()) continue;
                p.group = owner.name.empty() ? owner.type : owner.type + " " + owner.name;
                break;
            }
        }
        else if (call >= 0 && script.is(before, "(") && script.calls[call].type == "label") {
            p.name = script.calls[call].name;
            p.group = "labels in " + node;
        }
        else {
            continue;
        }

        // The rest of the expression, up to the end of the argument.
        int end = i + 1;
        for (int depth = 0; end < (int)script.tokens.size(); ++end) {
            if (script.is(end, "(")) ++depth;
            else if (script.is(end, ")") && depth-- == 0) break;
            else if (depth == 0 && (script.is(end, ",") || script.is(end, ";"))) break;
            else if (end > i + 1 && script.isWord(end) && (script.isWord(end - 1) || script.is(end - 1, ")"))) break;
        }
        const size_t rest = script.tokens[i].end;
        p.unit = m_text.substr(rest, script.tokens[end - 1].end - rest);
        p.unit.erase(0, p.unit.find_first_not_of(" *\t\r\n"));
        p.unit = p.unit.substr(0, p.unit.find('\n'));

        p.begin = negative ? script.tokens[i - 1].begin : script.tokens[i].begin;
        p.end = script.tokens[i].end;
        const std::string literal = script.word(i);
        p.value = (negative ? -1 : 1) * toNumber(literal);
        // Most inputs take fractions even where the script has a whole number, but counts don't.
        p.integer = false;
        for (const char *count : { "count", "steps", "quality", "resolution", "frequency", "journal" }) {
            p.integer = p.integer || (p.name.find(count) != std::string::npos && literal.find('.') == std::string::npos);
        }
        p.base = p.value;
        m_parameters.push_back(p);
    }

    if (keepBases && old.size() == m_parameters.size()) {
        for (size_t i = 0; i < old.size(); ++i) m_parameters[i].base = old[i].base;
    }
}

std::string EngineDocument::findEntry(const std::string &text) {
    const Script script(text);
    std::string node, engine;
    for (int i = 0; i < (int)script.tokens.size(); ++i) {
        if (script.is(i, "node") && script.isWord(i + 1)) {
            node = script.word(i + 1);
            if (node == "main") return "main()";
        }
        else if (script.is(i, "__out") && script.is(i + 1, ":") && script.is(i + 2, "engine") && !node.empty()) {
            engine = node;
        }
    }

    return engine.empty() ? "" : "set_engine(" + engine + "())";
}

bool EngineDocument::addFullSound() {
    struct Setting { const char *name, *value; };
    // The defaults of es/objects/objects.mr where those make a sound, a road car's where they don't.
    static const std::vector<Setting> engine = {
        { "flow_noise", "0.3" }, { "valve_jet", "1.0" }, { "mechanical_volume", "30.0" },
        { "timing_chain_teeth", "21.0" }, { "accessory_volume", "1.0" }, { "combustion_variation", "0.1" },
        { "cylinder_heat_transfer", "1.0" }, { "exhaust_heat_transfer", "1.0" } };
    static const std::vector<Setting> intake = {
        { "audio_volume", "1.0" }, { "throttle_noise", "1.0" }, { "port_noise", "1.0" },
        { "intake_tube_length", "0.4 * units.m" }, { "intake_tube_diameter", "7.0 * units.cm" },
        { "airbox_length", "0.3 * units.m" }, { "airbox_diameter", "20.0 * units.cm" },
        { "airbox_absorption", "0.3" },
        { "snorkel_length", "0.2 * units.m" }, { "snorkel_diameter", "6.0 * units.cm" } };
    static const std::vector<Setting> pipes = {
        { "pipe_diameter", "2.0 * units.inch" }, { "front_pipe_length", "1.0 * units.m" },
        { "catalyst_length", "0.15 * units.m" }, { "catalyst_diameter", "4.5 * units.inch" },
        { "resonator_length", "0.4 * units.m" }, { "resonator_diameter", "4.0 * units.inch" },
        { "mid_pipe_length", "1.0 * units.m" },
        { "muffler_length", "0.5 * units.m" }, { "muffler_diameter", "8.0 * units.inch" },
        { "muffler_absorption", "0.5" }, { "tailpipe_length", "0.5 * units.m" },
        { "jet_noise", "1.0" }, { "nonlinearity", "0.25" }, { "shell_volume", "1.0" } };
    constexpr double Frequency = 20000;

    const Script script(m_text);
    struct Edit { size_t begin, end; std::string text; };
    std::vector<Edit> edits;

    const auto missing = [&](const Call &call, const Call *parameters, const std::vector<Setting> &settings) {
        std::string added;
        for (const Setting &setting : settings) {
            if (script.findArgument(call, setting.name) >= 0) continue;
            if (parameters != nullptr && script.findArgument(*parameters, setting.name) >= 0) continue;
            added += std::string(",\n        ") + setting.name + ": " + setting.value;
        }

        return added;
    };
    const auto append = [&](const Call &call, std::string added) {
        if (added.empty() || call.close >= (int)script.tokens.size()) return;
        const int last = call.close - 1;
        const size_t at = script.tokens[last].end;
        // After a trailing comma, or as the only arguments, without one of its own.
        if (last == call.open || script.is(last, ",")) added.erase(0, 1);
        edits.push_back({ at, at, added });
    };
    // The "..._parameters" node that a node takes its defaults from.
    const auto parametersOf = [&](const Call &call) -> const Call * {
        const int named = std::max(script.findArgument(call, "parameters"), script.findArgument(call, "params"));
        const int first = (named >= 0) ? named : call.open + 1;
        if (!script.isWord(first) || script.is(first + 1, ":")) return nullptr;
        for (const Call &other : script.calls) {
            if (other.name == script.word(first) && other.type == call.type + "_parameters") return &other;
        }

        return nullptr;
    };

    std::vector<const Call *> done;
    for (const Call &call : script.calls) {
        if (call.type == "engine" || call.type == "wankel_engine") {
            // Both share the settings of the sound.
            append(call, missing(call, parametersOf(call), engine)
                + (script.findArgument(call, "simulation_frequency") < 0 ? ",\n        simulation_frequency: 20000" : ""));
            const int frequency = script.findArgument(call, "simulation_frequency");
            if (frequency >= 0 && script.tokens[frequency].type == Token::Type::Number
                && toNumber(script.word(frequency)) < Frequency
                && script.argumentEnd(call, frequency) == frequency + 1)
            {
                edits.push_back({ script.tokens[frequency].begin, script.tokens[frequency].end, "20000" });
            }
        }
        else if (call.type == "intake") {
            append(call, missing(call, parametersOf(call), intake));
        }
        else if (call.type == "exhaust_system") {
            const Call *parameters = parametersOf(call);
            const Call *target = (parameters != nullptr) ? parameters : &call;
            const bool hadPipes = script.findArgument(call, "muffler_length") >= 0
                || script.findArgument(*target, "muffler_length") >= 0;
            if (parameters != nullptr && std::find(done.begin(), done.end(), parameters) == done.end()) {
                append(*parameters, missing(call, parameters, pipes));
                done.push_back(parameters);
            }

            std::string added = (parameters == nullptr) ? missing(call, nullptr, pipes) : "";
            const int volume = script.findArgument(call, "audio_volume");
            if (volume < 0) {
                if (!hadPipes) added = ",\n        audio_volume: 1.0" + added;
            }
            else if (!hadPipes) {
                const size_t end = script.tokens[script.argumentEnd(call, volume) - 1].end;
                edits.push_back({ script.tokens[volume].begin, end, "1.0" });
            }
            append(call, added);
        }
    }

    if (edits.empty()) return false;
    std::sort(edits.begin(), edits.end(), [](const Edit &a, const Edit &b) { return a.begin > b.begin; });
    std::string text = m_text;
    for (const Edit &edit : edits) text.replace(edit.begin, edit.end - edit.begin, edit.text);
    if (text == m_text) return false;
    setText(text);
    commit();
    return true;
}
