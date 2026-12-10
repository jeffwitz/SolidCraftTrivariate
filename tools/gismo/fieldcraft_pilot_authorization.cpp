// Capability: fail-closed authorization for the frozen FieldCraft h0 pilot.

#include "fieldcraft_elasticity_internal.hpp"
#include <algorithm>
#include <array>
#include <boost/property_tree/json_parser.hpp>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits.h>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unistd.h>

#ifndef SCT_SOURCE_ROOT
#define SCT_SOURCE_ROOT "."
#endif

namespace fieldcraft {
std::string runGitBytes(const std::string &args) {
    const std::string command = "git -C \"" + std::string(SCT_SOURCE_ROOT) + "\" " + args;
    FILE *pipe = popen(command.c_str(), "r");
    if (!pipe) throw std::runtime_error("cannot run git to verify frozen pilot inputs");
    std::ostringstream output;
    char buffer[4096];
    std::size_t count = 0;
    do {
        count = std::fread(buffer, 1, sizeof(buffer), pipe);
        output.write(buffer, static_cast<std::streamsize>(count));
    } while (count == sizeof(buffer));
    const bool readFailed = std::ferror(pipe) != 0;
    const int status = pclose(pipe);
    if (readFailed || status != 0)
        throw std::runtime_error("git failed while verifying the committed pilot supplement");
    return output.str();
}

const std::string kAuthorizationRelativePath =
    "tests/references/gismo_elasticity/fieldcraft_h0_pilot_authorization.json";
const std::array<std::pair<const char *, const char *>, 32> kPinnedInputs = {{
    {"manifest", "tests/references/gismo_elasticity/manifests/fieldcraft_x64_y64_h0.json"},
    {"manifest_index", "tests/references/gismo_elasticity/manifests/index.json"},
    {"pilot_sequence", "docs/results/rust-gismo-fieldcraft-h0-pilot-sequence.md"},
    {"pre_run_gate", "tests/references/gismo_elasticity/fieldcraft_pre_run_gate_status.json"},
    {"campaign_environment", "tests/references/gismo_elasticity/campaign_environment.json"},
    {"oracle_environment", "tests/references/gismo_elasticity/oracle_environment.json"},
    {"gismo_mapper_audit", "tests/references/gismo_elasticity/gismo_mapper_audit.json"},
    {"boundary_load_audit", "tests/references/gismo_elasticity/boundary_load_audit.json"},
    {"scipy_oracle", "tests/references/gismo_elasticity/scipy_oracle.py"},
    {"structural_oracle", "tests/references/gismo_elasticity/oracle.py"},
    {"oracle_lock", "tests/references/gismo_elasticity/requirements-oracle.lock"},
    {"python_version", "tests/references/gismo_elasticity/python-version.txt"},
    {"pilot_protocol", "docs/results/rust-gismo-fieldcraft-elasticity-protocol.md"},
    {"campaign_capture_script", "scripts/benchmarking/gismo_fieldcraft/campaign_environment.py"},
    {"runner", "scripts/benchmarking/gismo_fieldcraft/run_scipy_h0_reference.py"},
    {"rust_runner", "scripts/benchmarking/gismo_fieldcraft/run_rust_h0_reference.py"},
    {"mechanical_job", "tests/references/mechanical_jobs/fieldcraft_bracket_hex_pa5.json"},
    {"source_model", "docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.model.json"},
    {"source_recipe", "docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.recipe.json"},
    {"campaign_wrapper", "scripts/benchmarking/gismo_fieldcraft/with_campaign_environment.py"},
    {"rust_h0_assembly_source", "examples/gismo_fieldcraft_h0_assembly.rs"},
    {"gismo_validator_source", "tools/gismo/fieldcraft_elasticity.cpp"},
    {"gismo_solver_source", "tools/gismo/fieldcraft_elasticity_solver.cpp"},
    {"gismo_pilot_authorization_source", "tools/gismo/fieldcraft_pilot_authorization.cpp"},
    {"gismo_internal_header", "tools/gismo/fieldcraft_elasticity_internal.hpp"},
    {"gismo_cmake", "tools/gismo/CMakeLists.txt"},
    {"bundle_converter", "scripts/benchmarking/gismo_fieldcraft/export_h0_bundle.py"},
    {"campaign_environment_support", "scripts/benchmarking/gismo_fieldcraft/campaign_environment_support.py"},
    {"pilot_comparator", "scripts/benchmarking/gismo_fieldcraft/compare_h0_pilot.py"},
    {"pilot_comparator_cli", "scripts/benchmarking/gismo_fieldcraft/h0_pilot_cli.py"},
    {"pilot_comparator_matrices", "scripts/benchmarking/gismo_fieldcraft/h0_pilot_matrices.py"},
    {"pilot_comparator_provenance", "scripts/benchmarking/gismo_fieldcraft/h0_pilot_provenance.py"}
}};
const std::array<const char *, 8> kEvidenceKeys = {{
    "all_pre_run_gates_passed", "q16_bundle_read_by_pinned_gismo",
    "q32_bundle_read_by_pinned_gismo", "gismo_mechanics_binary_pinned",
    "rust_h0_assembly_binary_pinned", "frozen_rust_cli_binary_pinned",
    "campaign_environment_refreshed_after_builds", "locked_scipy_environment_verified"
}};
const std::array<const char *, 8> kCommandKeys = {{
    "scipy_q16", "scipy_q32", "rust_q16", "rust_q32", "gismo_q16", "gismo_q32",
    "rust_assembly_q16", "rust_assembly_q32"
}};
const std::array<const char *, 6> kBundleFiles = {{
    "geometry.xml", "geometry-map.json", "boundary-map.json", "analysis-map.json",
    "export-audit.json", "source-manifest.json"
}};

std::string rootPath(const std::string &relative) {
    return pathJoin(SCT_SOURCE_ROOT, relative);
}

bool isSha256(const std::string &value) {
    return value.size() == 64 && std::all_of(value.begin(), value.end(), [](unsigned char ch) {
        return (ch >= '0' && ch <= '9') || (ch >= 'a' && ch <= 'f');
    });
}

std::set<std::string> childKeys(const Json &object, const std::string &label) {
    std::set<std::string> result;
    for (const auto &entry : object) {
        if (entry.first.empty() || !result.insert(entry.first).second)
            throw std::runtime_error(label + " must be a JSON object with unique named keys");
    }
    return result;
}

void requireKeys(const Json &object, const std::set<std::string> &expected,
                 const std::string &label) {
    if (childKeys(object, label) != expected)
        throw std::runtime_error(label + " has missing or unexpected keys");
}

std::vector<std::string> stringArray(const Json &array, const std::string &label) {
    std::vector<std::string> result;
    for (const auto &entry : array) {
        if (!entry.first.empty()) throw std::runtime_error(label + " must be a JSON array");
        try { result.push_back(entry.second.get_value<std::string>()); }
        catch (const std::exception &) { throw std::runtime_error(label + " contains a non-string value"); }
    }
    if (result.empty()) throw std::runtime_error(label + " must be nonempty");
    return result;
}

std::vector<int> integerArray(const Json &array, const std::string &label) {
    std::vector<int> result;
    for (const auto &entry : array) {
        if (!entry.first.empty()) throw std::runtime_error(label + " must be a JSON array");
        try { result.push_back(entry.second.get_value<int>()); }
        catch (const std::exception &) { throw std::runtime_error(label + " contains a non-integer value"); }
    }
    return result;
}

std::string recordedBundlePath(const std::vector<std::string> &command, int order) {
    std::string result;
    int declaredOrder = -1;
    for (std::size_t i = 0; i + 1 < command.size(); ++i) {
        if (command[i] == "--bundle") result = command[i + 1];
        if (command[i] == "--quadrature-order") {
            try { declaredOrder = std::stoi(command[i + 1]); }
            catch (const std::exception &) { throw std::runtime_error("recorded G+Smo command has invalid quadrature order"); }
        }
    }
    if (result.empty() || declaredOrder != order)
        throw std::runtime_error("recorded G+Smo argv lacks the expected bundle or quadrature order");
    return result;
}

void verifyCommittedInput(const std::string &relative, const std::string &expectedSha) {
    if (!isSha256(expectedSha)) throw std::runtime_error("authorization input hash is not a lowercase SHA-256: " + relative);
    const std::string bytes = readBytes(rootPath(relative));
    if (sha256(bytes) != expectedSha)
        throw std::runtime_error("authorization input SHA-256 mismatch: " + relative);
    if (runGitBytes("show HEAD:" + relative) != bytes)
        throw std::runtime_error("authorization input differs from committed HEAD: " + relative);
}

void verifyBundlePins(const Json &authorization, const std::vector<std::string> &q16,
                      const std::vector<std::string> &q32, const std::string &manifestSha) {
    const Json &bundleHashes = authorization.get_child("bundle_file_sha256");
    requireKeys(bundleHashes, {"q16", "q32"}, "bundle_file_sha256");
    const std::array<std::pair<int, std::vector<std::string>>, 2> commands = {{{16, q16}, {32, q32}}};
    std::array<std::map<std::string, std::string>, 2> hashes;
    std::array<std::string, 2> directories;
    for (const auto &request : commands) {
        const std::string qname = request.first == 16 ? "q16" : "q32";
        const std::string directory = recordedBundlePath(request.second, request.first);
        const int index = request.first == 16 ? 0 : 1;
        directories[index] = directory;
        const Json &files = bundleHashes.get_child(qname);
        std::set<std::string> expectedFiles;
        for (const char *name : kBundleFiles) expectedFiles.insert(name);
        requireKeys(files, expectedFiles, "bundle_file_sha256." + qname);
        for (const char *name : kBundleFiles) {
            const std::string expectedSha = files.get<std::string>(name);
            if (!isSha256(expectedSha) || fileHash(pathJoin(directory, name)) != expectedSha)
                throw std::runtime_error("authorization bundle hash mismatch: " + qname + "/" + name);
            hashes[index][name] = expectedSha;
        }
        const Json manifest = parseJson(pathJoin(directory, "source-manifest.json"));
        if (manifest.get<std::string>("manifest_sha256") != manifestSha)
            throw std::runtime_error("authorized bundle does not refer to the pinned h0 manifest");
    }
    for (const char *name : {"geometry.xml", "geometry-map.json", "boundary-map.json", "source-manifest.json"})
        if (hashes[0].at(name) != hashes[1].at(name))
            throw std::runtime_error("q16/q32 bundles do not share identical geometry and source data");
    Json a16 = parseJson(pathJoin(directories[0], "analysis-map.json"));
    Json a32 = parseJson(pathJoin(directories[1], "analysis-map.json"));
    a16.erase("quadrature_request"); a32.erase("quadrature_request");
    if (a16 != a32) throw std::runtime_error("q16/q32 analysis maps differ outside quadrature metadata");
    Json e16 = parseJson(pathJoin(directories[0], "export-audit.json"));
    Json e32 = parseJson(pathJoin(directories[1], "export-audit.json"));
    e16.erase("quadrature_request"); e32.erase("quadrature_request");
    e16.get_child("payload_sha256_excluding_audit").erase("analysis-map.json");
    e32.get_child("payload_sha256_excluding_audit").erase("analysis-map.json");
    if (e16 != e32) throw std::runtime_error("q16/q32 export audits differ outside quadrature-dependent fields");
}

std::string absolutePath(const std::string &path) {
    char resolved[PATH_MAX];
    if (!realpath(path.c_str(), resolved)) throw std::runtime_error("cannot resolve pinned executable: " + path);
    return resolved;
}

void verifyBinaryPins(const Json &authorization, const std::string &binaryPath,
                      const Json &environment) {
    const Json &executables = environment.get_child("campaign_executables");
    const Json &driver = executables.get_child("gismo_campaign_mechanics_driver");
    const Json &rustCli = executables.get_child("rust_cli");
    const Json *rustAssembly = nullptr;
    auto assembly = executables.get_child_optional("rust_h0_assembly");
    auto adapter = executables.get_child_optional("rust_h0_adapter");
    if (assembly) rustAssembly = &assembly.get();
    else if (adapter) rustAssembly = &adapter.get();
    if (!rustAssembly) throw std::runtime_error("campaign environment does not pin the Rust h0 assembly executable");
    const std::array<std::string, 3> paths = {{absolutePath(binaryPath),
        absolutePath(rustCli.get<std::string>("path")), absolutePath(rustAssembly->get<std::string>("path"))}};
    const std::array<std::string, 3> actual = {{fileHash(paths[0]), fileHash(paths[1]), fileHash(paths[2])}};
    if (actual[1] != rustCli.get<std::string>("sha256")
        || actual[2] != rustAssembly->get<std::string>("sha256")
        || paths[0] != absolutePath(driver.get<std::string>("path"))
        || actual[0] != driver.get<std::string>("sha256"))
        throw std::runtime_error("campaign environment executable identities or hashes are stale");
    bool pinned[3] = {false, false, false};
    const Json &pins = authorization.get_child("binary_sha256");
    for (const auto &entry : pins) {
        const std::string &key = entry.first;
        const std::string hash = entry.second.get_value<std::string>();
        if (key.empty() || !isSha256(hash)) throw std::runtime_error("binary_sha256 contains an invalid entry");
        int role = -1;
        if (key == "rust_cli" || key == "frozen_rust_cli") role = 1;
        else if (key.find("rust_h0") != std::string::npos) role = 2;
        else if (key.find("gismo") != std::string::npos || key == "fieldcraft_elasticity") role = 0;
        if (role < 0 && key.find('/') != std::string::npos) {
            const std::string path = absolutePath(key.front() == '/' ? key : rootPath(key));
            for (int candidate = 0; candidate < 3; ++candidate)
                if (path == paths[candidate]) role = candidate;
        }
        if (role < 0 || hash != actual[role])
            throw std::runtime_error("binary_sha256 has an unknown role or mismatched executable: " + key);
        pinned[role] = true;
    }
    if (!pinned[0] || !pinned[1] || !pinned[2])
        throw std::runtime_error("binary_sha256 must pin G+Smo, Rust CLI and Rust h0 adapter binaries");
}

std::string validateAuthorizationIdentity(const Json &auth, const Arguments &args, const std::string &sequenceSha) {
    std::set<std::string> keys = {"schema", "status", "fieldcraft_h0_pilot_authorized", "case", "level",
        "quadrature_orders", "pilot_sequence_sha256", "manifest_sha256", "evidence", "input_sha256",
        "binary_sha256", "bundle_file_sha256", "commands"};
    requireKeys(auth, keys, "authorization record");
    if (auth.get<std::string>("schema") != "fieldcraft_h0_pilot_authorization_v1"
        || auth.get<std::string>("status") != "authorized"
        || !auth.get<bool>("fieldcraft_h0_pilot_authorized")
        || auth.get<std::string>("case") != "x64_y64" || auth.get<int>("level") != 0
        || auth.get<std::string>("pilot_sequence_sha256") != args.supplement_sha
        || sequenceSha != args.supplement_sha
        || integerArray(auth.get_child("quadrature_orders"), "quadrature_orders") != std::vector<int>({16, 32}))
        throw std::runtime_error("authorization does not match the frozen x64_y64 h0 q16/q32 sequence");
    return auth.get<std::string>("manifest_sha256");
}

void verifyInputAndRecordPins(const Json &auth, const std::string &manifestSha,
                              const std::string &authorizationPath) {
    std::set<std::string> expected;
    for (const auto &input : kPinnedInputs) expected.insert(input.first);
    const Json &pins = auth.get_child("input_sha256");
    requireKeys(pins, expected, "input_sha256");
    for (const auto &input : kPinnedInputs) verifyCommittedInput(input.second, pins.get<std::string>(input.first));
    if (pins.get<std::string>("manifest") != manifestSha || !isSha256(manifestSha))
        throw std::runtime_error("authorization manifest SHA does not match the pinned source manifest");
    if (runGitBytes("show HEAD:" + kAuthorizationRelativePath) != readBytes(authorizationPath))
        throw std::runtime_error("authorization record differs from committed HEAD");
}

void verifyRuntimeGate(const Json &gate, const Json &environment, const Json &auth,
                       const std::string &sequenceSha) {
    const Json &pins = auth.get_child("input_sha256");
    if (gate.get<std::string>("pilot_sequence_sha256", "") != sequenceSha
        || !gate.get<bool>("fieldcraft_solve_enabled", false))
        throw std::runtime_error("frozen pre-run gate keeps this FieldCraft pilot disabled");
    const Json &record = gate.get_child("passed.campaign_environment_snapshot");
    const std::string environmentBytes = readBytes(rootPath(kPinnedInputs[4].second));
    const std::string environmentSha = sha256(environmentBytes);
    const std::string embeddedSha = environment.get<std::string>("manifest_sha256", "");
    if (!record.get<bool>("campaign_launch_allowed", false)
        || !record.get<bool>("gismo_campaign_mechanics_binary_pinned", false))
        throw std::runtime_error("frozen pre-run record has not cleared campaign launch gates");
    if (!isSha256(embeddedSha)
        || environmentSha != pins.get<std::string>("campaign_environment")
        || record.get<std::string>("file_sha256", "") != environmentSha
        || record.get<std::string>("embedded_manifest_sha256", "") != embeddedSha)
        throw std::runtime_error("campaign environment raw or embedded SHA does not match the authorized snapshot");
    const Json &readiness = environment.get_child("campaign_readiness");
    if (!readiness.get<bool>("environment_capture_complete", false)
        || !readiness.get<bool>("frozen_toolchain_pins_match", false)
        || !readiness.get<bool>("gismo_campaign_driver_hash_recorded", false)
        || !readiness.get<bool>("rust_h0_assembly_driver_hash_recorded", false))
        throw std::runtime_error("campaign environment/executables are not fully pinned and refreshed");
    if (!readiness.get_child("blockers").empty())
        throw std::runtime_error("campaign environment still has readiness blockers");
    const Json &wrapper = environment.get_child("process_local_protocol_wrapper");
    if (wrapper.get<std::string>("path") != "scripts/benchmarking/gismo_fieldcraft/with_campaign_environment.py"
        || wrapper.get<std::string>("sha256") != pins.get<std::string>("campaign_wrapper"))
        throw std::runtime_error("campaign process wrapper differs from the authorized source input");
    const Json &evidence = auth.get_child("evidence");
    std::set<std::string> expected;
    for (const char *key : kEvidenceKeys) expected.insert(key);
    requireKeys(evidence, expected, "evidence");
    for (const char *key : kEvidenceKeys)
        if (!evidence.get<bool>(key)) throw std::runtime_error("authorization evidence gate is false: " + std::string(key));
}

std::map<std::string, std::vector<std::string>> readCommandPins(const Json &auth,
                                                                 const Arguments &args) {
    const Json &commands = auth.get_child("commands");
    std::set<std::string> expected;
    for (const char *key : kCommandKeys) expected.insert(key);
    requireKeys(commands, expected, "commands");
    std::map<std::string, std::vector<std::string>> result;
    for (const char *key : kCommandKeys) result.emplace(key, stringArray(commands.get_child(key), key));
    // Recorded gismo_q* vectors include argv[0] exactly as the child receives it.
    const std::string runKey = args.quadrature_order == 16 ? "gismo_q16" : "gismo_q32";
    if (result.at(runKey) != args.argv)
        throw std::runtime_error("actual fieldcraft_elasticity argv differs from committed command vector");
    return result;
}

std::string requireFrozenPilotGate(const Arguments &args, const std::string &binaryPath) {
    if (!isSha256(args.supplement_sha)) throw std::runtime_error("pilot sequence must be a SHA-256 value");
    const std::string authPath = rootPath(kAuthorizationRelativePath);
    const std::string sequence = readBytes(rootPath("docs/results/rust-gismo-fieldcraft-h0-pilot-sequence.md"));
    const std::string authorizationBytes = readBytes(authPath);
    std::istringstream authorizationStream(authorizationBytes);
    Json auth;
    try { boost::property_tree::read_json(authorizationStream, auth); }
    catch (const std::exception &error) {
        throw std::runtime_error("invalid JSON in committed authorization record: " + std::string(error.what()));
    }
    const Json gate = parseJson(rootPath(kPinnedInputs[3].second));
    const Json environment = parseJson(rootPath(kPinnedInputs[4].second));
    const std::string manifestSha = validateAuthorizationIdentity(auth, args, sha256(sequence));
    verifyInputAndRecordPins(auth, manifestSha, authPath);
    verifyRuntimeGate(gate, environment, auth, args.supplement_sha);
    const auto commands = readCommandPins(auth, args);
    verifyBundlePins(auth, commands.at("gismo_q16"), commands.at("gismo_q32"), manifestSha);
    verifyBinaryPins(auth, binaryPath, environment);
    if (readBytes(authPath) != authorizationBytes)
        throw std::runtime_error("pre-run authorization changed while the G+Smo gate was validating it");
    return sha256(authorizationBytes);
}


} // namespace fieldcraft
