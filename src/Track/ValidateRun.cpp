//
// validate(): every check of a RUN that needs only the input values, in one place.
//
#include "Track/ValidateRun.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "AbsBeamline/BeamBeam.h"
#include "AbsBeamline/ElementBase.h"
#include "BuildInfo.h"
#include "Physics/Physics.h"
#include "Physics/Units.h"
#include "Track/DecayChain.h"
#include "Utilities/OpalException.h"
#include "changes.h"

namespace opalx::run {

    namespace {

        const AttributeEntry* attribute(const ObjectDescription& object, const std::string& name) {
            for (const AttributeEntry& entry : object.attributes) {
                if (entry.name == name) return &entry;
            }
            return nullptr;
        }

        /// Value of a string attribute; empty if it has none.
        std::string text(const ObjectDescription& object, const std::string& name) {
            const AttributeEntry* entry = attribute(object, name);
            if (entry == nullptr || !entry->hasValue || !entry->error.empty()) return "";
            const std::string* value = std::get_if<std::string>(&entry->value);
            return value != nullptr ? *value : "";
        }

        /// Value of a real attribute; 0 if it has none.
        double number(const ObjectDescription& object, const std::string& name) {
            const AttributeEntry* entry = attribute(object, name);
            if (entry == nullptr || !entry->hasValue || !entry->error.empty()) return 0;
            const double* value = std::get_if<double>(&entry->value);
            return value != nullptr ? *value : 0;
        }

        /// Value of a bool attribute; false if it has none.
        bool flag(const ObjectDescription& object, const std::string& name) {
            const AttributeEntry* entry = attribute(object, name);
            if (entry == nullptr || !entry->hasValue || !entry->error.empty()) return false;
            const bool* value = std::get_if<bool>(&entry->value);
            return value != nullptr && *value;
        }

    }  // namespace

    std::vector<std::string> validate(const RunDescription& run) {
        std::vector<std::string> errors;
        const TrackDescription& track = run.track;
        const ObjectDescription& cmd  = track.run;

        // An input stating an older OPTION, VERSION is refused while a later release changed the
        // meaning of some input; without OPTION, VERSION it states this release.
        const int currentVersion =
                (buildinfo::version_major * 100 + buildinfo::version_minor) * 100;
        if (run.options.version < currentVersion) {
            const unsigned int fileVersion = run.options.version / 100;
            std::string changes;
            for (const auto& [version, change] : Versions::changes) {
                if (version > fileVersion) changes += change + "\n";
            }
            if (!changes.empty()) {
                errors.push_back(
                        "Version mismatch: the input states OPTION, VERSION = "
                        + std::to_string(run.options.version)
                        + ", and later releases changed the meaning of the input:\n" + changes
                        + "Make sure you understand these changes and adjust the input file "
                          "accordingly. Then add\nOPTION, VERSION = "
                        + std::to_string(currentVersion) + ";\nto the input file.");
            }
        }

        if (text(cmd, "METHOD").empty()) {
            errors.push_back("The attribute \"METHOD\" isn't set for the \"RUN\" command");
        }

        // Field solver.
        if (text(cmd, "FIELDSOLVER").empty()) {
            errors.push_back("\"FIELDSOLVER\" must be set in \"RUN\" command.");
        } else if (!run.fieldSolver) {
            errors.push_back("FieldSolverCmd \"" + text(cmd, "FIELDSOLVER") + "\" not found.");
        }

        // There is no command that defines a boundary geometry.
        if (const std::string geometry = text(cmd, "BOUNDARYGEOMETRY");
            !geometry.empty() && geometry != "NONE") {
            errors.push_back(
                    "BOUNDARYGEOMETRY \"" + geometry
                    + "\" is not supported; OPALX has no boundary geometries. Use NONE.");
        }

        // Every MONITOR and PROBE of the line writes its own loss file, as HDF5 or as ASCII.
        std::map<std::string, int> monitorFiles;
        for (const ElementDescription& element : run.line.elements) {
            if (element.elementType != ElementBase::getTypeString(ElementType::MONITOR)) continue;
            if (monitorFiles.empty() && !run.options.asciidump && !run.options.enableHDF5) {
                errors.push_back(
                        "You must select an OPTION to save Loss data files\n"
                        "Please, choose 'ENABLEHDF5=TRUE' or 'ASCIIDUMP=TRUE'");
            }
            const std::string file =
                    ElementBase::outputFileName(element.object.name, text(element.object, "OUTFN"));
            if (++monitorFiles[file] == 2) {
                errors.push_back("Duplicate file name for output, '" + file + "', detected");
            }
        }

        // RUN TURNS: a whole number of turns, on a RING only.
        if (track.turns) {
            const double turns = *track.turns;
            std::ostringstream value;
            value << turns;
            if (!std::isfinite(turns) || turns < 1 || turns != std::floor(turns)) {
                errors.push_back(
                        "TURNS = " + value.str() + " is not a whole number of at least 1.");
            } else if (turns > 9007199254740992.0) {
                // Above 2^53 a double no longer holds every whole number.
                errors.push_back("TURNS = " + value.str() + " is too large.");
            }
            if (!run.line.closed) {
                errors.push_back("TURNS needs a RING; LINE \"" + run.line.name + "\" is open.");
            }
        }

        // TRACK EKINSTOP: a kinetic energy above 0.
        if (track.ekinStop && !(std::isfinite(*track.ekinStop) && *track.ekinStop > 0)) {
            std::ostringstream value;
            value << *track.ekinStop * Units::eV2GeV;
            errors.push_back("EKINSTOP = " + value.str() + " GeV is not a number above 0.");
        }

        // BEAMBEAM: one per line, on an open line. The OPEN CartesianPIC3D solve adds its mirror
        // per energy bin, and no cathode plane may take that pass; the mirror pass is not tested
        // with the kernel copies of REPEATS. Its witnesses are beams of the TRACK;
        // buildElements() reports a malformed WITNESS_CONTAINERS.
        const std::string collisionType = ElementBase::getTypeString(ElementType::BEAMBEAM);
        std::vector<const ElementDescription*> collisions;
        for (const ElementDescription& element : run.line.elements) {
            if (element.elementType == collisionType) collisions.push_back(&element);
        }
        if (collisions.size() > 1) {
            std::string listed;
            for (const ElementDescription* element : collisions) {
                listed += (listed.empty() ? "\"" : ", \"") + element->object.name + "\"";
            }
            errors.push_back(
                    "LINE \"" + run.line.name + "\" has " + std::to_string(collisions.size())
                    + " BEAMBEAM elements (" + listed + "); at most one is supported.");
        }
        if (!collisions.empty()) {
            const std::string element = "BEAMBEAM \"" + collisions.front()->object.name + "\"";
            if (run.fieldSolver && track.fieldSolverType != "OPEN") {
                errors.push_back(
                        element + " needs FIELDSOLVER TYPE=OPEN, the solver that adds the mirror "
                        "bunch; FIELDSOLVER \"" + run.fieldSolver->name + "\" has TYPE="
                        + track.fieldSolverType + ".");
            }
            if (run.fieldSolver && !run.binning) {
                errors.push_back(
                        element + " needs a BINNING, since the mirror bunch is composed per "
                        "energy bin: set BINS on FIELDSOLVER \"" + run.fieldSolver->name + "\".");
            }
            if (run.fieldSolver) {
                const double repeats = number(*run.fieldSolver, "REPEATS");
                if (repeats > 0) {
                    std::ostringstream value;
                    value << repeats;
                    errors.push_back(
                            element
                            + " cannot be combined with repeated bunches, but FIELDSOLVER \""
                            + run.fieldSolver->name + "\" sets REPEATS=" + value.str() + ".");
                }
            }
            for (const ObjectDescription& source : run.emissionSources) {
                for (const char* plane : {"ZEROFACE_R0Z", "SHIFTED_GREENS_FUNCTION"}) {
                    if (!flag(source, plane)) continue;
                    errors.push_back(
                            element + " cannot be combined with a cathode plane, but "
                            "EMISSIONSOURCE \"" + source.name + "\" sets " + plane + "=TRUE.");
                }
            }
            if (run.line.closed) {
                errors.push_back(
                        element + " needs an open LINE; \"" + run.line.name + "\" is a RING.");
            }
            std::set<std::string> checked;
            for (const ElementDescription* collision : collisions) {
                if (!checked.insert(collision->object.name).second) continue;
                std::vector<std::size_t> witnesses;
                try {
                    witnesses =
                            BeamBeam::parseWitnesses(text(collision->object, "WITNESS_CONTAINERS"));
                } catch (const OpalException&) {
                    continue;
                }
                for (const std::size_t index : witnesses) {
                    if (index < track.beamNames.size()) continue;
                    errors.push_back(
                            "BEAMBEAM \"" + collision->object.name
                            + "\": WITNESS_CONTAINERS names beam " + std::to_string(index)
                            + ", but TRACK BEAMS has " + std::to_string(track.beamNames.size())
                            + " beams, numbered from 0.");
                }
            }
        } else if (run.fieldSolver && flag(*run.fieldSolver, "DISABLEOUTSIDEBB")) {
            errors.push_back(
                    "FIELDSOLVER \"" + run.fieldSolver->name
                    + "\" sets DISABLEOUTSIDEBB=TRUE, but LINE \"" + run.line.name
                    + "\" has no BEAMBEAM, so space charge would never be solved.");
        }

        // Beams, in TRACK BEAMS order.
        const std::vector<std::string>& names = track.beamNames;
        std::vector<const BeamDescription*> beams;
        if (names.empty()) {
            errors.push_back("No beam specified: set TRACK::BEAM or TRACK::BEAMS.");
        }
        for (const std::string& name : names) {
            const BeamDescription* found = nullptr;
            for (const BeamDescription& beam : run.beams) {
                if (beam.object.name == name) found = &beam;
            }
            if (name.empty()) {
                errors.push_back("Empty beam name in resolved beam list.");
            } else if (found == nullptr) {
                errors.push_back("Beam \"" + name + "\" not found.");
            }
            beams.push_back(found);
        }
        const bool beamsFound =
                !beams.empty() && std::find(beams.begin(), beams.end(), nullptr) == beams.end();
        if (!beamsFound) return errors;

        for (const BeamDescription* beam : beams) {
            if (beam->isPhoton) {
                errors.push_back(
                        "TRACK does not support BEAM, PARTICLE=PHOTON yet. Photon beams may be "
                        "defined for future OPALX features, but they are currently rejected "
                        "during tracking.");
            }
        }

        // RK4 does not transport spin.
        for (std::size_t i = 0; track.timeIntegrator == "RK4" && i < beams.size(); ++i) {
            if (beams[i]->hasPolarization) {
                errors.push_back(
                        "Beam \"" + names[i]
                        + "\" has a POLARIZATION, but TRACK TIMEINTEGRATOR = \"RK4\" does not "
                          "transport spin. Use TIMEINTEGRATOR = \"BORIS\".");
            }
        }

        // A SINGLEGAP acts on the straight drifts of the BORIS schemes.
        for (const ElementDescription& element : run.line.elements) {
            if (track.timeIntegrator != "RK4"
                || element.elementType != ElementBase::getTypeString(ElementType::SINGLEGAP)) {
                continue;
            }
            errors.push_back(
                    "SINGLEGAP \"" + element.object.name
                    + "\" cannot be tracked with TRACK TIMEINTEGRATOR = \"RK4\": RK4 has no "
                      "drifts in which the gap could act. Use TIMEINTEGRATOR = \"BORIS\".");
            break;
        }

        // Decay chains: a beam named as another beam's DAUGHTERBEAM follows the first beam of
        // its chain and has no momentum or emission sources of its own.
        std::optional<std::vector<std::size_t>> roots;
        {
            std::vector<std::string> daughters;
            std::vector<bool> hasDecay;
            for (const BeamDescription* beam : beams) {
                daughters.push_back(beam->daughterBeam);
                hasDecay.push_back(
                        std::find(
                                beam->globalProcesses.begin(), beam->globalProcesses.end(), "DECAY")
                        != beam->globalProcesses.end());
            }
            try {
                roots = resolveDecayRoots(names, daughters, hasDecay);
            } catch (const OpalException& error) {
                errors.push_back(error.what());
            }
        }
        if (roots && (*roots)[0] != 0) {
            errors.push_back(
                    "The first beam in BEAMS (\"" + names[0]
                    + "\") receives decay daughters (DAUGHTERBEAM of another beam). List beam \""
                    + names[(*roots)[0]] + "\" first.");
        }
        for (std::size_t i = 0; roots && i < beams.size(); ++i) {
            if ((*roots)[i] == i) continue;
            if (beams[i]->hasExplicitEnergy) {
                errors.push_back(
                        "\"GAMMA\", \"ENERGY\" and \"PC\" are not allowed on beam \"" + names[i]
                        + "\": it receives decay daughters (DAUGHTERBEAM of another beam) and "
                          "uses the reference particle of beam \""
                        + names[(*roots)[i]] + "\".");
            }
            if (beams[i]->hasEmissionSources) {
                errors.push_back(
                        "\"SOURCES\" is not allowed on beam \"" + names[i]
                        + "\": it receives particles only from decays (DAUGHTERBEAM of another "
                          "beam).");
            }
        }

        // Emission sources of every beam that starts its own decay chain.
        for (std::size_t i = 0; roots && i < beams.size(); ++i) {
            if ((*roots)[i] != i) continue;
            const BeamDescription& beam = *beams[i];
            if (!beam.emissionSourceListError.empty()) {
                errors.push_back(beam.emissionSourceListError);
            } else if (!beam.emissionSourceListFound) {
                errors.push_back(
                        "EmissionSourceList \"" + beam.emissionSourceList + "\" not found.");
            } else if (beam.sources.empty()) {
                errors.push_back(
                        "Emission sources list for beam '" + names[i]
                        + "' must contain at least one EMISSIONSOURCE.");
            }
        }

        // The distribution of every source.
        for (std::size_t i = 0; roots && i < beams.size(); ++i) {
            if ((*roots)[i] == i) {
                for (const SourceDescription& source : beams[i]->sources) {
                    if (!source.distributionFound) {
                        errors.push_back(
                                "Distribution \"" + source.distribution
                                + "\" not found; emission source \"" + source.name
                                + "\" names it as its DISTRIBUTION.");
                    }
                }
            }
        }

        // Generated distributions take the reference momentum from GAMMA, ENERGY or PC, and
        // REFDIRECTION applies to file distributions only.
        for (std::size_t i = 0; roots && i < beams.size(); ++i) {
            bool fileSource = false, generatedSource = false;
            if ((*roots)[i] == i) {
                for (const SourceDescription& source : beams[i]->sources) {
                    if (source.distributionType == "FROMFILE"
                        || source.distributionType == "EMITTEDFROMFILE") {
                        fileSource = true;
                    } else if (!source.distributionType.empty()) {
                        generatedSource = true;
                    }
                }
            }
            if (generatedSource && !beams[i]->hasExplicitEnergy) {
                errors.push_back(
                        "The energy of beam \"" + names[i]
                        + "\" hasn't been set. Set either \"GAMMA\", \"ENERGY\" or \"PC\" on "
                          "the BEAM command.");
            }
            if (beams[i]->hasReferenceDirection && !fileSource) {
                errors.push_back(
                        "\"REFDIRECTION\" on beam \"" + names[i]
                        + "\" needs a FROMFILE or EMITTEDFROMFILE distribution.");
            }
        }

        // Beam stops (TRACK ZSTOP, RUN TURNS and TRACK EKINSTOP for the first beam, BEAM ZSTOP /
        // UNTILMAXSTEPS for others).
        const auto quoted = [&](std::size_t i) {
            return "\"" + names[i] + "\"";
        };
        for (std::size_t i = 0; i < beams.size(); ++i) {
            const BeamDescription& beam = *beams[i];
            if (beam.zStop && i == 0) {
                errors.push_back(
                        "Beam " + quoted(i)
                        + " is the first beam of the TRACK; set its stop with TRACK ZSTOP, not "
                          "BEAM ZSTOP.");
            }
            if (beam.zStop && roots && (*roots)[i] != i) {
                errors.push_back(
                        "Beam " + quoted(i)
                        + " receives decay daughters and does not start at the start of the "
                          "line, so it cannot have a ZSTOP.");
            }
            const bool zStop = beam.zStop.has_value() || (i == 0 && track.zStopGiven);
            if (zStop && beam.untilMaxSteps) {
                errors.push_back(
                        "Beam " + quoted(i) + " has both a ZSTOP" + (i == 0 ? " (from TRACK)" : "")
                        + " and UNTILMAXSTEPS; give only one of them.");
            }
            if (i == 0 && track.turns && beam.untilMaxSteps) {
                errors.push_back(
                        "Beam " + quoted(i)
                        + " has both TURNS (from RUN) and UNTILMAXSTEPS; give only one of them.");
            }
            if (i == 0 && track.ekinStop && beam.untilMaxSteps) {
                errors.push_back(
                        "Beam " + quoted(i)
                        + " has both EKINSTOP (from TRACK) and UNTILMAXSTEPS; give only one of "
                          "them.");
            }
        }

        return errors;
    }

    std::string joinErrors(const std::vector<std::string>& errors) {
        std::string joined;
        for (const std::string& error : errors) {
            if (!joined.empty()) joined += "\n";
            joined += error;
        }
        return joined;
    }

}  // namespace opalx::run
