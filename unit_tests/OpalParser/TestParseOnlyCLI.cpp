// CLI checks run OPALX in isolated processes: expected MPI_Abort failures must
// not terminate the test driver. All decks/startup/include files are generated
// here; no Python interpreter, external test script or fixture data is needed.
#include <gtest/gtest.h>

#include <cerrno>
#include <chrono>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>

#include "TemporaryDirectory.h"

extern char** environ;

namespace {
    namespace fs = std::filesystem;
    std::string executable;
    std::string driver;
    std::vector<std::string> launcher;

    struct InputCase {
        std::string name;
        std::string input;
        std::map<std::string, std::string> files{};
        std::string startup{};
        bool valid = true;
        std::string diagnostic{};
        std::vector<std::string> arguments{};
    };

    const std::vector<InputCase> cases = {
            {.name  = "definitions_and_tracks",
             .input = "REAL length = 1;\nD: DRIFT, L=length;\nL: LINE=(D);\nTRACK, LINE=L, "
                      "BEAM=\"missing\";\nRUN, "
                      "FIELDSOLVER=\"missing\";\nENDTRACK;\nTRACK;\nRUN;\nENDTRACK;\n"},
            {.name  = "external_data_and_physics_are_not_validated",
             .input = "C: RFCAVITY, L=-1, FMAPFN=\"missing.map\";\nD: DISTRIBUTION, TYPE=FROMFILE, "
                      "FNAME=\"missing.dat\";\nB: BEAM, PARTICLE=ELECTRON;\nCOF, LINE=\"missing\", "
                      "BEAM=\"missing\";\nDUMPEMFIELDS, FILE_NAME=\"forbidden.dat\";\nTRACK, "
                      "LINE=\"missing\", BEAM=\"missing\"; RUN; ENDTRACK;\n"},
            {.name       = "unknown_command",
             .input      = "NOTACOMMAND;",
             .valid      = false,
             .diagnostic = "unknown"},
            {.name       = "unknown_attribute",
             .input      = "D: DRIFT, TYPO=1;",
             .valid      = false,
             .diagnostic = "TYPO"},
            {.name = "expression", .input = "REAL x = 1 + ;", .valid = false},
            {.name       = "run_attribute",
             .input      = "TRACK; RUN, TYPO=1; ENDTRACK;",
             .valid      = false,
             .diagnostic = "TYPO"},
            {.name  = "structured_statement_in_track",
             .input = "TRACK; IF (TRUE) { RUN; } ENDTRACK;"},
            {.name = "run_outside_track", .input = "RUN;", .valid = false},
            {.name       = "unclosed_track",
             .input      = "TRACK; RUN;",
             .valid      = false,
             .diagnostic = "ENDTRACK"},
            {.name       = "quit_does_not_close_track",
             .input      = "TRACK; QUIT;",
             .valid      = false,
             .diagnostic = "ENDTRACK"},
            {.name       = "missing_semicolon",
             .input      = "REAL x = 1",
             .valid      = false,
             .diagnostic = "terminated"},
            {.name       = "missing_bracket",
             .input      = "L: LINE=(D;",
             .valid      = false,
             .diagnostic = "bracket"},
            {.name       = "missing_compound_brace",
             .input      = "{ REAL x = 1;",
             .valid      = false,
             .diagnostic = "missing '}'"},
            {.name       = "missing_if_body",
             .input      = "IF (TRUE)",
             .valid      = false,
             .diagnostic = "requires a statement"},
            {.name       = "missing_else_body",
             .input      = "IF (TRUE) REAL x=1; ELSE",
             .valid      = false,
             .diagnostic = "requires a statement"},
            {.name       = "missing_while_body",
             .input      = "WHILE (FALSE)",
             .valid      = false,
             .diagnostic = "requires a statement"},
            {.name  = "include",
             .input = "CALL, FILE=\"child.in\"; REAL y=x+1;",
             .files = {{"child.in", "REAL x=2;"}}},
            {.name       = "include_error",
             .input      = "CALL, FILE=\"child.in\";",
             .files      = {{"child.in", "BOGUS;"}},
             .valid      = false,
             .diagnostic = "child.in"},
            {.name = "missing_include", .input = "CALL, FILE=\"missing.in\";", .valid = false},
            {.name       = "macro_and_condition",
             .input      = "check(): MACRO { TRACK; RUN; ENDTRACK; };\nIF (x == 2) check(); ELSE "
                           "BOGUS;\n",
             .startup    = "REAL x=2;",
             .valid      = false,
             .diagnostic = "unknown"},
            {.name = "macro_error", .input = "check(): MACRO { BOGUS; }; check();", .valid = false},
            {.name    = "startup_simulation_suppressed",
             .input   = "REAL x=1;",
             .startup = "TRACK; RUN; ENDTRACK;"},
            {.name  = "option_and_loop",
             .input = "OPTION, ECHO=FALSE; REAL i=0; WHILE (i < 2) { i=i+1; TRACK; RUN; ENDTRACK; "
                      "}"},
            {.name      = "missing_input",
             .input     = "",
             .valid     = false,
             .arguments = {"--parse-only", "missing.in"}},
            {.name      = "restart_needs_no_checkpoint",
             .input     = "TRACK; RUN; ENDTRACK;",
             .arguments = {"--input", "input.in", "--parse-only", "--restart", "missing.h5"}},
            {.name  = "shell_commands_suppressed",
             .input = "SYSTEM, \"touch forbidden\"; PSYSTEM, \"touch forbidden2\";"},
            {.name      = "positional_and_trailing_flag",
             .input     = "TRACK; RUN; ENDTRACK;",
             .arguments = {"input.in", "--parse-only"}},
            {.name  = "inactive_if_expression",
             .input = "IF (FALSE) { REAL x=1+; }",
             .valid = false},
            {.name  = "inactive_else_expression",
             .input = "IF (TRUE) { REAL x=1; } ELSE { REAL y=1+; }",
             .valid = false},
            {.name  = "inactive_while_expression",
             .input = "WHILE (FALSE) { REAL x=1+; }",
             .valid = false},
            {.name  = "nested_inactive_branches",
             .input = "IF (FALSE) { IF (TRUE) { REAL x=1; } ELSE { REAL x=1+; } }",
             .valid = false},
            {.name  = "nested_inactive_while",
             .input = "IF (FALSE) { WHILE (TRUE) { REAL x=1+; } }",
             .valid = false},
            {.name       = "inactive_if_unknown_command",
             .input      = "IF (FALSE) { BOGUS; }",
             .valid      = false,
             .diagnostic = "unknown"},
            {.name       = "inactive_while_attribute",
             .input      = "WHILE (FALSE) { D: DRIFT, TYPO=1; }",
             .valid      = false,
             .diagnostic = "TYPO"},
            {.name  = "inactive_runtime_values",
             .input = "IF (FALSE) { REAL x=missing+SQRT(-1); VECTOR v={EVAL(missing),1/0}; }"},
            {.name  = "inactive_index_values",
             .input = "VECTOR v={1,2}; IF (FALSE) { v[missing+1]=SQRT(-1); }"},
            {.name  = "inactive_assignment_isolation",
             .input = "REAL x=1; IF (FALSE) { x=0; } IF (x==1) { REAL ok=1; } ELSE { CALL, "
                      "FILE=\"missing.in\"; }"},
            {.name  = "inactive_else_isolation",
             .input = "REAL x=1; IF (TRUE) { x=2; } ELSE { x=3; } IF (x==2) { REAL ok=1; } ELSE { "
                      "CALL, FILE=\"missing.in\"; }"},
            {.name  = "inactive_while_isolation",
             .input = "REAL x=1; WHILE (FALSE) { x=3; } IF (x==1) { REAL ok=1; } ELSE { CALL, "
                      "FILE=\"missing.in\"; }"},
            {.name  = "inactive_array_isolation",
             .input = "VECTOR v={1,2}; IF (FALSE) { v[1]=99; } IF (v[1]==1) { REAL ok=1; } ELSE { "
                      "CALL, FILE=\"missing.in\"; }"},
            {.name  = "branch_constant_definitions",
             .input = "IF (TRUE) { CONST REAL x=1; } ELSE { CONST REAL x=2; } IF (x==1) { REAL "
                      "ok=1; } ELSE { CALL, FILE=\"missing.in\"; }"},
            {.name  = "inactive_include_and_option",
             .input = "IF (FALSE) { CALL, FILE=\"missing.in\"; OPTION, STATDUMPFREQ=-1; SYSTEM, "
                      "\"touch forbidden\"; }"},
            {.name = "inactive_track", .input = "IF (FALSE) { TRACK; RUN; ENDTRACK; }"},
            {.name       = "inactive_track_attribute",
             .input      = "IF (FALSE) { TRACK; RUN, TYPO=1; ENDTRACK; }",
             .valid      = false,
             .diagnostic = "TYPO"},
            {.name       = "inactive_track_end_required",
             .input      = "IF (FALSE) { TRACK; RUN; }",
             .valid      = false,
             .diagnostic = "ENDTRACK"},
            {.name  = "inactive_track_end_isolation",
             .input = "TRACK; IF (FALSE) { ENDTRACK; } RUN; ENDTRACK;"},
            {.name = "inactive_run_context", .input = "IF (FALSE) { RUN; }", .valid = false},
            {.name  = "inactive_local_definitions",
             .input = "IF (FALSE) { D: DRIFT, L=1; COPY: D, L=2; L: LINE=(D,COPY); }"},
            {.name  = "inactive_macro_expansion",
             .input = "check(v): MACRO { REAL x=v+; }; IF (FALSE) { check(1); }",
             .valid = false},
            {.name  = "inactive_stop_does_not_hide_syntax",
             .input = "IF (FALSE) { STOP; REAL x=1+; }",
             .valid = false},
            {.name  = "inactive_nested_condition",
             .input = "IF (FALSE) { WHILE (1+) { REAL x=1; } }",
             .valid = false},
            {.name  = "inactive_deferred_boolean",
             .input = "BOOL b:=missing>0; IF (FALSE) { IF (b) { REAL x=1; } }"},
            {.name = "inactive_local_vector", .input = "IF (FALSE) { VECTOR v={1,2}; v[1]=2; }"},
            {.name  = "inactive_local_macro",
             .input = "IF (FALSE) { make(d): MACRO { d: DRIFT, L=missing; }; make(Q); L: LINE=(Q); "
                      "}"},
            {.name    = "macro_and_condition_valid_both_paths",
             .input   = "check(): MACRO { TRACK; RUN; ENDTRACK; }; IF (x==2) check(); ELSE { REAL "
                        "unused=0; }",
             .startup = "REAL x=2;"},
            {.name  = "inactive_string_isolation",
             .input = "STRING path=\"child.in\"; IF (FALSE) { path=\"missing.in\"; } CALL, "
                      "FILE=path;",
             .files = {{"child.in", "REAL x=1;"}}},
            {.name  = "inactive_element_redefinition_isolation",
             .input = "D: DRIFT, L=1; IF (FALSE) { D: DRIFT, L=2; } IF (D->L==1) { REAL ok=1; } "
                      "ELSE { CALL, FILE=\"missing.in\"; }"},
            {.name       = "inactive_endtrack_does_not_hide_syntax",
             .input      = "TRACK; IF (FALSE) { ENDTRACK; RUN, TYPO=1; } RUN; ENDTRACK;",
             .valid      = false,
             .diagnostic = "TYPO"},
            {.name       = "inactive_track_cannot_consume_outer_input",
             .input      = "IF (FALSE) TRACK; RUN; ENDTRACK;",
             .valid      = false,
             .diagnostic = "ENDTRACK"}};

    std::string readFile(const fs::path& path) {
        std::ifstream input(path, std::ios::binary);
        if (!input) throw std::runtime_error("Cannot read " + path.string());
        return {std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
    }

    void writeFile(const fs::path& path, const std::string& text) {
        std::ofstream output(path, std::ios::binary);
        output << text;
        output.close();
        if (!output) throw std::runtime_error("Cannot write " + path.string());
    }

    struct Snapshot {
        std::map<std::string, std::string> files;
        std::set<std::string> directories;
    };

    Snapshot snapshot(const fs::path& root) {
        Snapshot result;
        for (const auto& entry : fs::recursive_directory_iterator(root)) {
            const auto name = entry.path().lexically_relative(root).generic_string();
            if (entry.is_regular_file()) result.files[name] = readFile(entry.path());
            if (entry.is_directory()) result.directories.insert(name);
        }
        return result;
    }

    // POSIX process isolation matches OPALX's supported Linux/macOS test hosts.
    // The parent never initializes MPI/Kokkos or embeds OPALX. Build argv and the
    // environment before fork; the child only sets up descriptors/cwd and execs.
    // In particular, use argv directly rather than shell-interpreting test paths.
    bool runOPALX(
            const fs::path& work, const fs::path& log, const InputCase& test,
            const std::vector<std::string>& childLauncher) {
        std::vector<std::string> command = childLauncher;
        command.push_back(executable);
        const auto arguments =
                test.arguments.empty()
                        ? std::vector<std::string>{"--parse-only", "--input", "input.in"}
                        : test.arguments;
        command.insert(command.end(), arguments.begin(), arguments.end());
        std::vector<char*> argv;
        for (auto& argument : command)
            argv.push_back(argument.data());
        argv.push_back(nullptr);

        // Keep launcher HOME/XDG/scratch files beside the checked input tree, all
        // owned by this case's TemporaryDirectory. Never inherit user locations.
        // OPALX still reads the generated HOME/init.opal, checked separately below.
        const auto workspace                            = work.parent_path();
        const std::map<std::string, fs::path> locations = {
                {"HOME", workspace / "home"},
                {"XDG_CONFIG_HOME", workspace / "home/.config"},
                {"XDG_CACHE_HOME", workspace / "home/.cache"},
                {"XDG_DATA_HOME", workspace / "home/.local/share"},
                {"XDG_STATE_HOME", workspace / "home/.local/state"},
                {"XDG_RUNTIME_DIR", workspace / "runtime"},
                {"TMPDIR", workspace / "scratch"},
                {"TMP", workspace / "scratch"},
                {"TEMP", workspace / "scratch"}};
        for (const auto& [name, path] : locations) {
            fs::create_directories(path);
            fs::permissions(path, fs::perms::owner_all, fs::perm_options::replace);
        }
        std::vector<std::string> environment;
        for (char** item = environ; *item; ++item) {
            const std::string entry(*item);
            if (!locations.count(entry.substr(0, entry.find('=')))) environment.push_back(entry);
        }
        for (const auto& [name, path] : locations)
            environment.push_back(name + "=" + path.string());
        std::vector<char*> envp;
        for (auto& item : environment)
            envp.push_back(item.data());
        envp.push_back(nullptr);

        const int output = open(log.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0600);
        if (output < 0) throw std::runtime_error("Cannot open child output log");
        const pid_t child = fork();
        if (child == 0) {
            if (setpgid(0, 0) != 0 || chdir(work.c_str()) != 0 || dup2(output, STDOUT_FILENO) < 0
                || dup2(output, STDERR_FILENO) < 0)
                _exit(127);
            close(output);
            environ = envp.data();
            execvp(argv.front(), argv.data());
            _exit(127);
        }
        const int forkError = errno;
        close(output);
        if (child < 0)
            throw std::runtime_error("Cannot fork OPALX: " + std::string(std::strerror(forkError)));

        const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(30);
        int status          = 0;
        for (;;) {
            const pid_t finished = waitpid(child, &status, WNOHANG);
            if (finished == child) return WIFEXITED(status) && WEXITSTATUS(status) == 0;
            if (finished < 0 && errno != EINTR) throw std::runtime_error("Cannot wait for OPALX");
            if (std::chrono::steady_clock::now() >= deadline) {
                // This group contains only the launcher/children from this case.
                kill(-child, SIGKILL);
                kill(child, SIGKILL);  // Also cover a child not yet scheduled into its group.
                while (waitpid(child, &status, 0) < 0 && errno == EINTR) {
                }
                throw std::runtime_error("OPALX exceeded its 30 s timeout\n" + readFile(log));
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
        }
    }

    class ParseOnlyCLI : public ::testing::TestWithParam<InputCase> {};

    TEST_P(ParseOnlyCLI, ValidatesWithoutFilesystemSideEffects) {
        const auto& test = GetParam();
        opalx::test::TemporaryDirectory directory("opalx-parse");
        const auto work = directory.path() / "work";
        fs::create_directories(work);
        const auto home = directory.path() / "home";
        fs::create_directories(home);
        writeFile(home / "init.opal", test.startup);
        writeFile(work / "input.in", test.input);
        writeFile(work / "errormsg.txt", "preserve me");
        for (const auto& [name, content] : test.files)
            writeFile(work / name, content);
        const auto before = snapshot(work);
        // Keep captured output outside the checked input tree.
        const auto log     = directory.path() / "output.log";
        const bool success = runOPALX(work, log, test, launcher);
        const auto output  = readFile(log);
        EXPECT_EQ(success, test.valid) << output;
        EXPECT_EQ(output.find("Syntax validation succeeded") != std::string::npos, test.valid)
                << output;
        if (!test.diagnostic.empty()) {
            EXPECT_NE(output.find(test.diagnostic), std::string::npos) << output;
        }
        EXPECT_EQ(readFile(home / "init.opal"), test.startup);
        const auto after = snapshot(work);
        EXPECT_EQ(before.files, after.files) << output;
        EXPECT_EQ(before.directories, after.directories) << output;
    }

    TEST(ParseOnlyIsolation, LauncherFilesStayWithinWorkspace) {
        opalx::test::TemporaryDirectory directory("opalx-launcher");
        const auto work = directory.path() / "work";
        const auto home = directory.path() / "home";
        fs::create_directories(work);
        fs::create_directories(home);
        const InputCase test{.name = "launcher", .input = "REAL x=1;"};
        writeFile(work / "input.in", test.input);
        writeFile(home / "init.opal", "");
        const auto before = snapshot(work);
        std::vector<std::string> wrapped{driver, "--fixture-launcher"};
        wrapped.insert(wrapped.end(), launcher.begin(), launcher.end());
        const auto log = directory.path() / "output.log";
        ASSERT_TRUE(runOPALX(work, log, test, wrapped)) << readFile(log);
        EXPECT_EQ(before.files, snapshot(work).files);
        EXPECT_EQ(before.directories, snapshot(work).directories);
        EXPECT_EQ(readFile(home / "init.opal"), "");
        EXPECT_EQ(readFile(home / ".config/uenv/config.toml"), "generated launcher config");
        for (const auto& relative :
             {"home/.cache", "home/.local/share", "home/.local/state", "runtime", "scratch"})
            EXPECT_EQ(readFile(directory.path() / relative / "launcher.fixture"), "generated");
    }

    // Native stand-in for a launcher which writes HOME/XDG configuration before
    // executing its child. It needs no external script, input or reference data.
    int fixtureLauncher(int argc, char** argv) {
        if (argc < 3) return 2;
        const auto home = fs::path(std::getenv("HOME"));
        fs::create_directories(home / ".config/uenv");
        writeFile(home / ".config/uenv/config.toml", "generated launcher config");
        for (const auto* name :
             {"XDG_CACHE_HOME", "XDG_DATA_HOME", "XDG_STATE_HOME", "XDG_RUNTIME_DIR", "TMPDIR"})
            writeFile(fs::path(std::getenv(name)) / "launcher.fixture", "generated");
        execvp(argv[2], argv + 2);
        return 127;
    }

    INSTANTIATE_TEST_SUITE_P(
            InputDecks, ParseOnlyCLI, ::testing::ValuesIn(cases),
            [](const ::testing::TestParamInfo<InputCase>& info) {
                return info.param.name;
            });
}  // namespace

int main(int argc, char** argv) {
    if (argc > 1 && std::string(argv[1]) == "--fixture-launcher")
        return fixtureLauncher(argc, argv);
    driver = fs::absolute(argv[0]).string();
    ::testing::InitGoogleTest(&argc, argv);
    if (argc < 2 || (argc > 2 && std::string(argv[2]) != "--launcher")) {
        std::fprintf(stderr, "Usage: TestParseOnlyCLI OPALX_EXECUTABLE [--launcher COMMAND ...]\n");
        return 2;
    }
    executable = fs::absolute(argv[1]).string();
    for (int i = 3; i < argc; ++i)
        launcher.emplace_back(argv[i]);
    return RUN_ALL_TESTS();
}
