#include <gtest/gtest.h>

#include "../scripting/include/compiler.h"

#include <filesystem>
#include <fstream>
#include <string>
#include <unistd.h>

namespace {
    // Compiles a script, and returns its errors: none if it is fine.
    std::string errorsOf(const std::string &script) {
        const auto path = std::filesystem::temp_directory_path()
            / ("engine-sim-script-test-" + std::to_string(getpid()) + ".mr");
        std::ofstream(path, std::ios::binary) << script;

        es_script::Compiler compiler;
        compiler.initialize();
        compiler.setLogPath("");
        compiler.addSearchPath(ENGINE_SIM_ES_PATH);
        const bool compiled = compiler.compile(piranha::IrPath(path.string()));
        const std::string errors = compiler.getErrors();
        compiler.destroy();
        std::filesystem::remove(path);

        EXPECT_EQ(compiled, errors.empty());
        return errors;
    }

    const std::string Node = "import \"types/atomic_types.mr\"\nprivate node a {\n    input x: 1.0;\n    alias output __out: x;\n}\n";
}

TEST(ScriptTests, AScriptOfAnyEditorCompiles) {
    EXPECT_EQ(errorsOf(Node + "a(2.0)\n"), "");
    EXPECT_EQ(errorsOf("\xEF\xBB\xBF" + Node + "a(2.0)\n"), "");

    std::string windows;
    for (char c : Node + "a(2.0) // a comment\n/* and\n another */\n") {
        if (c == '\n') windows += '\r';
        windows += c;
    }
    EXPECT_EQ(errorsOf(windows), "");
}

// While one types, a script is often like this. Each of these used to end the program.
TEST(ScriptTests, ABrokenScriptIsAnError) {
    const std::string unexpected = "Unexpected token", unidentified = "Unidentified token";
    EXPECT_NE(errorsOf(Node + "a(((x: 1.0, 2.0)))\n").find(unexpected), std::string::npos);
    EXPECT_NE(errorsOf(Node + "a(((,)))\n").find(unexpected), std::string::npos);
    EXPECT_NE(errorsOf(Node + "a(2.0)\n/* never closed").find(unidentified), std::string::npos);
    EXPECT_NE(errorsOf(Node + "a(0xFFFFFFFFFFFFFFFFFFFF)\n").find(unidentified), std::string::npos);
}

TEST(ScriptTests, NumbersOfAnySizeCompile) {
    EXPECT_EQ(errorsOf(Node + "a(99999999999999999999999)\n"), "");
    EXPECT_EQ(errorsOf(Node + "a(1" + std::string(400, '0') + ".0)\n"), "");
    EXPECT_EQ(errorsOf(Node + "a(0." + std::string(400, '0') + "1)\n"), "");
}
