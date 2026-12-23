#ifndef ATG_ENGINE_SIM_COMPILER_H
#define ATG_ENGINE_SIM_COMPILER_H

#include "language_rules.h"

#include "engine_sim.h"
#include "piranha.h"

#include <ostream>
#include <string>
#include <vector>

namespace es_script {

    class Compiler {
    public:
        struct Output {
            Engine *engine = nullptr;
            Vehicle *vehicle = nullptr;
            Transmission *transmission = nullptr;
            Simulator::Parameters simulatorParameters;
            ApplicationSettings applicationSettings;

            std::vector<Function *> functions;
        };

    private:
        static Output *s_output;

    public:
        Compiler();
        ~Compiler();

        static Output *output();

        void initialize();
        void addSearchPath(const std::string &path);
        // Errors also go to this file; an empty path keeps them in memory only.
        void setLogPath(const std::string &path) { m_logPath = path; }
        const std::string &getErrors() const { return m_errors; }
        bool compile(const piranha::IrPath &path);
        // Runs what was compiled. Where the script fails, getErrors() says why, and the output is what it made until then.
        Output execute();
        void destroy();

    private:
        void printError(const piranha::CompilationError *err, std::ostream &file) const;

    private:
        LanguageRules m_rules;
        piranha::Compiler *m_compiler;
        piranha::NodeProgram m_program;
        std::string m_logPath = "error_log.log";
        std::string m_errors;
    };

} /* namespace es_script */

#endif /* ATG_ENGINE_SIM_COMPILER_H */