#ifndef ATG_ENGINE_SIM_ENGINE_DOCUMENT_H
#define ATG_ENGINE_SIM_ENGINE_DOCUMENT_H

#include <string>
#include <vector>

// An engine script being edited, and the numbers found in it, each of which can be changed in place. The
// script itself is all there is: nothing is kept about the engine that saving it would lose.
class EngineDocument {
    public:
        struct Parameter {
            size_t begin, end;      // the literal in the text, with its sign
            std::string group;      // what it belongs to: "exhaust_system exhaust0"
            std::string name;
            std::string unit;       // what the script does with the number: "units.mm"
            double value;
            double base;            // its value before it was last dragged about, which sets a slider's range
            bool integer;
        };

        bool open(const std::string &path);
        // Writes the script there, which is the file being edited from then on.
        bool save(const std::string &path);

        const std::string &getText() const { return m_text; }
        void setText(const std::string &text);
        const std::vector<Parameter> &getParameters() const { return m_parameters; }
        void setParameter(int index, double value);

        // Marks the end of an edit, which undo goes back over in one go.
        void commit();
        bool canUndo() const { return m_historyIndex > 0; }
        bool canRedo() const { return m_historyIndex + 1 < (int)m_history.size(); }
        void undo();
        void redo();

        // Sets what the script leaves out to simulate its whole sound: the pipes and silencers, the intake,
        // the mechanical noise and what the gas does. What it sets already stays, but for the volume of
        // each exhaust, which is meant for a recorded impulse response. Returns whether anything changed.
        bool addFullSound();

        const std::string &getPath() const { return m_path; }
        std::string getName() const;    // the file's, without its folder and extension
        bool isModified() const { return m_text != m_saved; }
        // As opened, or as full sound left it: nothing the user would miss.
        bool isUntouched() const { return m_text == m_untouched; }
        // Makes it so, with nothing to undo.
        void setUntouched();
        bool hasChangedOnDisk() const;

        // Whether the script describes an engine that can be run, and how: "main()" or "set_engine(name())".
        static std::string findEntry(const std::string &text);

    private:
        void parse(bool keepBases);
        void restore(int index);

        std::string m_path;
        std::string m_text, m_saved, m_untouched;
        std::vector<Parameter> m_parameters;
        // Never empty: the editor also takes text where no engine could be opened.
        std::vector<std::string> m_history{ std::string() };
        int m_historyIndex = 0;
        long long m_fileTime = 0;
};

#endif /* ATG_ENGINE_SIM_ENGINE_DOCUMENT_H */
