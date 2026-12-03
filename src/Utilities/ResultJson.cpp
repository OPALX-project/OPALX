#include "Utilities/ResultJson.h"
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <memory>
#include <random>
#include "AbstractObjects/OpalData.h"

namespace opalx::report {
    namespace {
        void require(const std::string& command, bool ok, const std::string& message) {
            if (!ok) throw OpalException(command, message);
        }
    }  // namespace
    // Protect the top-level deck and every disk input opened during this run.
    // Canonical paths cover spelling/symlink aliases; equivalent also covers hard links.
    void validateResultOutput(const std::string& command, const std::string& output) {
        namespace fs = std::filesystem;
        std::error_code error;
        const auto destination = fs::weakly_canonical(output, error);
        require(command, !error,
                "Cannot resolve " + command + " OUTPUT " + output + ": " + error.message());
        const bool destinationExists = fs::exists(output, error);
        require(command, !error,
                "Cannot inspect " + command + " OUTPUT " + output + ": " + error.message());
        auto inputs          = OpalData::getInstance()->getInputFiles();
        const auto mainInput = OpalData::getInstance()->getInputFn();
        if (!mainInput.empty()) inputs.push_back(mainInput);
        for (const auto& input : inputs) {
            const auto source = fs::weakly_canonical(input, error);
            require(command, !error,
                    "Cannot resolve " + command + " input " + input + ": " + error.message());
            const auto message = command + " OUTPUT resolves to an input file: " + output;
            require(command, destination != source, message);
            if (destinationExists) {
                const bool sourceExists = fs::exists(input, error);
                require(command, !error,
                        "Cannot inspect " + command + " input " + input + ": " + error.message());
                if (sourceExists) {
                    const bool same = fs::equivalent(output, input, error);
                    require(command, !error,
                            "Cannot compare " + command + " OUTPUT " + output + " with input "
                                    + input + ": " + error.message());
                    require(command, !same, message);
                }
            }
        }
    }
    // Keep the previous result intact until a complete replacement is closed.
    // Exclusive creation applies the umask without changing process-global state;
    // the short sibling name does not consume the destination basename's NAME_MAX.
    void writeResult(
            const std::string& command, const std::string& output, const std::string& json) {
        validateResultOutput(command, output);
        namespace fs    = std::filesystem;
        const auto fail = [&](const char* operation, int error) {
            throw OpalException(
                    command, std::string(operation) + " " + command + " OUTPUT " + output + ": "
                                     + std::strerror(error));
        };
        const fs::path directory = fs::path(output).parent_path();
        std::random_device random;
        fs::path temporary;
        int fd = -1;
        for (unsigned attempt = 0; attempt < 64; ++attempt) {
            std::ostringstream name;
            name << ".optics-" << std::hex << std::setfill('0') << std::setw(8)
                 << static_cast<std::uint32_t>(random());
            temporary = directory / name.str();
            fd        = ::open(temporary.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0666);
            if (fd >= 0) break;
            if (errno != EEXIST) fail("Cannot create temporary", errno);
        }
        require(command, fd >= 0,
                "Cannot create a unique temporary " + command + " OUTPUT for " + output);
        struct Cleanup {
            const fs::path& path;
            int descriptor;
            bool remove = true;
            ~Cleanup() {
                if (descriptor >= 0) ::close(descriptor);
                std::error_code ignored;
                if (remove) fs::remove(path, ignored);
            }
        } cleanup{temporary, fd};
        struct stat created;
        if (::fstat(fd, &created) != 0) fail("Cannot inspect temporary", errno);
        // Write privately, then restore the creation mode or existing destination mode.
        if (::fchmod(fd, 0600) != 0) fail("Cannot secure temporary", errno);
        struct FileCloser {
            void operator()(FILE* value) const noexcept { (void)std::fclose(value); }
        };
        std::unique_ptr<FILE, FileCloser> file(::fdopen(fd, "w"));
        if (!file) fail("Cannot open temporary", errno);
        cleanup.descriptor = -1;  // The FILE now owns the descriptor.
        if (std::fwrite(json.data(), 1, json.size(), file.get()) != json.size())
            fail("Error writing", errno);
        if (std::fflush(file.get()) != 0) fail("Error flushing", errno);
        mode_t mode = created.st_mode & 0777;
        struct stat existing;
        if (::stat(output.c_str(), &existing) == 0) {
            // chown can clear permission bits, so restore the mode afterwards.
            if (existing.st_gid != created.st_gid
                && ::fchown(fd, static_cast<uid_t>(-1), existing.st_gid) != 0)
                fail("Cannot preserve group for", errno);
            mode = existing.st_mode & 0777;
        } else if (errno != ENOENT)
            fail("Cannot inspect existing", errno);
        if (::fchmod(fd, mode) != 0) fail("Cannot set permissions for", errno);
        if (std::fclose(file.release()) != 0) fail("Error closing", errno);
        validateResultOutput(command, output);  // Recheck aliases immediately before publication.
        std::error_code error;
        fs::rename(temporary, output, error);
        require(command, !error,
                "Cannot replace " + command + " OUTPUT " + output + ": " + error.message());
        cleanup.remove = false;
    }
}  // namespace opalx::report
