// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

#include <fcntl.h>
#include <stdio.h>
#include <unistd.h>

#include <chrono>
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <functional>
#include <memory>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#ifndef DISABLEMPI
#include "mpi.h"
#endif

#include "Evolution.h"
#include "ForwardLightCone.h"
#include "GluonMultiplicity.h"
#include "Init.h"
#include "InputFile.h"
#include "Instrumentation.h"
#include "JIMWLK.h"
#include "Lattice.h"
#include "Matrix.h"
#include "Parameters.h"
#include "PrettyOstream.h"
#include "Random.h"
#include "WilsonLineIO.h"
#include "device/DeviceBackend.h"

// IPGLASMA_GIT_DESCRIBE, generated at every build by
// CMakeModules/GitDescribe.cmake (src/CMakeLists.txt)
#include "GitDescribe.h"

#define _SECURE_SCL 0
#define _HAS_ITERATOR_DEBUGGING 0

using std::cout;
using std::endl;
using std::ifstream;
using std::ofstream;
using std::string;
using std::stringstream;

// The HDF5 collection script; CMake sets its absolute path, so a run can
// start in any directory.
#ifndef IPGLASMA_HDF5_SCRIPT
#define IPGLASMA_HDF5_SCRIPT "utilities/combine_events_into_hdf5.py"
#endif

bool readInput(Parameters *param, int argc, char *argv[], int rank);
bool readInputFile(Parameters *param, const std::string &file_name, int rank);
void seedRandom(Parameters *param, Random *random, int rank, int size,
                PrettyOstream &messager);
void setUpDevice(Parameters *param, PrettyOstream &messager);
void runEvent(Parameters *param, Random *random, int rank, int size, int iev,
              int nev, double inputQsMuRatio, int &h5Flag);
int runBatch(const std::string &listFile, int rank, int size);
std::string ratioGroupKey(const std::string &inputFile);
int runRatioGroup(
    const std::vector<std::string> &dirs, std::size_t first, std::size_t end,
    const std::string &listFile, int rank, int size,
    const std::function<bool(const std::string &)> &enter,
    const std::function<void()> &restore);
void display_logo();
void writeparams(Parameters *param);

// set by CMake from the project version (src/CMakeLists.txt)
#ifndef IPGLASMA_VERSION
#error "IPGLASMA_VERSION is not set; build IP-Glasma with CMake"
#endif

// "IP-Glasma <version>", followed by "(git <description>)" when the code was
// built from a git checkout, e.g. "IP-Glasma 2.0.0 (git 2.0.0-14-g1a2b3c4)"
std::string versionString() {
    std::string version = "IP-Glasma " IPGLASMA_VERSION;
    const std::string git = IPGLASMA_GIT_DESCRIBE;
    if (!git.empty()) version += " (git " + git + ")";
    return version;
}

// main program 1
int main(int argc, char *argv[]) {
    // "ipglasma --version" prints the version and exits, without MPI
    if (argc == 2 && std::string(argv[1]) == "--version") {
        std::cout << versionString() << std::endl;
        return 0;
    }
    // "ipglasma --features" lists optional ways of running this version
    // supports (one per line), so that a driver can test for them
    if (argc == 2 && std::string(argv[1]) == "--features") {
        // batch: runBatch(); ratio-groups: any number of its directories
        // that differ only in QsMuRatio cost little more than one
        // (Init::initRatios()), so they belong in one process
        std::cout << "batch" << std::endl << "ratio-groups" << std::endl;
        return 0;
    }
    // "ipglasma --batch <list>": one event in each directory of <list> (see
    // runBatch), in one process
    const bool batch = argc == 3 && std::string(argv[1]) == "--batch";

    int rank;
    int size;

    int nev = 1;
    if (argc == 3 && !batch) {
        nev = atoi(argv[2]);
    }

#ifndef DISABLEMPI
    // initialize MPI
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);  // get current process id
    MPI_Comm_size(MPI_COMM_WORLD, &size);  // get number of processes
#else
    rank = 0;
    size = 1;
#endif

    ipg::Profiler::instance().initialize(rank);

    int h5Flag = 0;
    PrettyOstream messager;
    if (rank == 0) messager.info("[main::main]: " + versionString());

    if (batch) {
        const int status = runBatch(argv[2], rank, size);
#ifndef DISABLEMPI
        MPI_Finalize();
#endif
        return status;
    }

    Parameters paramStorage;
    Parameters *param = &paramStorage;
    param->run.MPIRank = rank;
    param->run.MPISize = size;
    param->run.eventsPerRank = nev;

    // read and validate the parameters from the input file
    if (!readInput(param, argc, argv, rank)) {
#ifndef DISABLEMPI
        MPI_Finalize();
#endif
        return 1;
    }
    // the geometry files of read Wilson lines set QsMuRatio for their event
    // only (Init::readGeometry())
    const double inputQsMuRatio = param->colorCharge.QsMuRatio;

    Random randomStorage;
    Random *random = &randomStorage;
    seedRandom(param, random, rank, size, messager);

    setUpDevice(param, messager);

    // event loop starts ...
    for (int iev = 0; iev < nev; iev++) {
        runEvent(param, random, rank, size, iev, nev, inputQsMuRatio,
                 h5Flag);
    }

#ifndef DISABLEMPI
    // The ranks exchange no data and run their events independently (a
    // barrier after each event made every rank wait for the slowest event of
    // each round, issue #117). This is the only synchronization: every rank
    // must have finished appending its last event to its RESULTS_rank*.h5
    // before rank 0 merges (and deletes) those files. It is profiled as the
    // pseudo-event -1, so the time a rank waits for the slowest one shows up
    // in its profile.
    ipg::Profiler::instance().beginEvent(-1);
    {
        IPG_PROFILE_SCOPE("mpi.barrier");
        MPI_Barrier(MPI_COMM_WORLD);
    }
    ipg::Profiler::instance().endEvent();
#endif

    if (h5Flag == 1 && rank == 0) {
        int status = 0;
        stringstream collect_command;
        collect_command << "python3 \"" << IPGLASMA_HDF5_SCRIPT << "\" ."
                        << " --output_filename RESULTS"
                        << " --combine_hdf5_files_only";
        status = system(collect_command.str().c_str());
        if (status == 0) {
            messager << "[main::main]: Combined all per-rank HDF5 files "
                        "into RESULTS.h5.";
            messager.flush("info");
        } else {
            messager << "[main::main]: combine_events_into_hdf5.py exited "
                        "with status "
                     << status
                     << " while combining the per-rank HDF5 "
                        "files.";
            messager.flush("warning");
        }
    }

#ifndef DISABLEMPI
    MPI_Finalize();
#endif

    return 0;
}

void display_logo() {
    cout << endl;
    cout << "--------------------------------------------------------------"
            "----"
            "--"
            "---------"
         << endl;
    cout << "| Classical Yang-Mills evolution with IP-Glasma initial "
            "configurations      |"
         << endl;
    cout << "--------------------------------------------------------------"
            "----"
            "--"
            "---------"
         << endl;
    cout << "| References:                                                 "
            "    "
            "  "
            "        |"
         << endl;
    cout << "| B. Schenke, P. Tribedy, R. Venugopalan                      "
            "    "
            "  "
            "        |"
         << endl;
    cout << "| Phys. Rev. Lett. 108, 252301 (2012) and Phys. Rev. C86, "
            "034908 "
            "(2012)     |"
         << endl;
    cout << "| H. Mäntysaari, B. Schenke, C. Shen and W. Zhao "
            "           "
            "        "
            "        |"
         << endl;
    cout << "| Phys. Rev. Lett. 135, 022302 (2025)                             "
            "          |"
         << endl;
    cout << "--------------------------------------------------------------"
            "----"
            "--"
            "---------"
         << endl;

    cout << "This version uses Qs as obtained from IP-Sat using the sum "
            "over "
            "proton T_p(b)"
         << endl;
    cout << "This is a simple MPI version that runs many events in one "
            "job. No "
            "communication."
         << endl;

    cout << "Run using large lattices to improve convergence of the root "
            "finder "
            "in initial condition. "
         << "Recommended: 600x600 using L=30fm" << endl;
    cout << endl;
}

bool readInput(Parameters *param, int argc, char *argv[], int rank) {
    // the first given argument is taken to be the input file name
    // if none is given, that file name is "input"
    const string file_name = (argc > 1) ? argv[1] : "input";
    return readInputFile(param, file_name, rank);
}

bool readInputFile(Parameters *param, const std::string &file_name, int rank) {
    PrettyOstream messager;
    if (rank == 0) {
        messager << "[main::readInput]: Reading parameters from \"" << file_name
                 << "\".";
        messager.flush("info");
    }

    const InputFile input(file_name);
    std::vector<string> errors = param->readInput(input);
    // checks combining several parameters need all values read
    if (errors.empty()) errors = param->validationErrors();
    if (!errors.empty()) {
        if (rank == 0) {
            for (const string &error : errors) {
                messager << "[main::readInput]: " << error;
                messager.flush("error");
            }
            messager << "[main::readInput]: Invalid input parameters. "
                        "Exiting.";
            messager.flush("error");
        }
        return false;
    }
    return true;
}

void writeparams(Parameters *param) {
    // write the values of all input parameters this event used to
    // "usedParameters<id>.dat", in input-file syntax (see OUTPUT.md)
    stringstream strup_name;
    strup_name << "usedParameters" << param->event.eventId << ".dat";
    ofstream fout1(strup_name.str());
    time_t rawtime = time(0);
    fout1 << "# Input parameters used by " << versionString() << " for event "
          << param->event.eventId << ", written " << ctime(&rawtime);
    fout1 << "# This file is a valid input file. Running it does not "
             "reproduce this event:\n"
             "# the random numbers also depend on the MPI rank and the "
             "event's position in\n"
             "# the run, and subNucleonParamSet -1\n"
             "# draws a new posterior parameter set.\n";
    param->writeInputParameters(fout1);
    if (param->subnucleon.subNucleonParamType > 0) {
        // these values are not input parameters in this case, so they are
        // not in the list above
        fout1 << std::setprecision(9) << "# Posterior parameter set used: "
              << param->event.subNucleonParamSet << "\n#   m "
              << param->subnucleon.m << ", BG " << param->subnucleon.BG
              << ", BGq " << param->subnucleon.BGq << ", smearingWidth "
              << param->subnucleon.smearingWidth << ", Nq "
              << param->subnucleon.Nq << ", QsMuRatio "
              << param->colorCharge.QsMuRatio << ", dqMin "
              << param->subnucleon.dqMin << "\n";
    }
}

// Seeds the run's random generator from the parameters (seed, seed = -1:
// drawn, or the file seedList), as for every run (also each directory of a
// batch run, which so gives the same random numbers as a run of its own).
void seedRandom(Parameters *param, Random *random, int rank, int size,
                PrettyOstream &messager) {
    // initialize random generator with the seed from the input file, from
    // std::random_device or from the file seedList
    if (!param->random.useSeedList) {
        if (param->random.seed < 0) {
            // one seed for the whole run, drawn on rank 0, which replaces
            // -1: the file names and usedParameters<id>.dat carry it, and a
            // rerun with it gives the same events
            unsigned long long drawn = 0;
            if (rank == 0) {
                std::random_device ran_dev;
                drawn = ran_dev();
            }
#ifndef DISABLEMPI
            MPI_Bcast(&drawn, 1, MPI_UNSIGNED_LONG_LONG, 0, MPI_COMM_WORLD);
#endif
            param->random.seed = static_cast<long long>(drawn);
            if (rank == 0) {
                messager << "[main::main]: Drew the random seed " << drawn
                         << "; seed " << drawn << " repeats this run.";
                messager.flush("info");
            }
        }
        const unsigned long long rnum =
            static_cast<unsigned long long>(param->random.seed);
        param->run.randomSeed = rankSeed(rnum, rank);
        messager << "[main::main]: Random seed = " << param->run.randomSeed;
        if (rank > 0) {
            messager << " (seed " << rnum << " on MPI rank " << rank << ")";
        }
        messager << ".";
        messager.flush("info");
        random->init_genrand64(param->run.randomSeed);
        random->gslRandomInit(param->run.randomSeed);
    } else {
        ifstream fin;
        fin.open("seedList");
        std::vector<unsigned long long int> seedList(size, 0);
        if (fin) {
            for (int i = 0; i < size; i++) {
                if (!(fin >> seedList[i])) {
                    messager.error(
                        "[main::main]: Not enough random seeds (or a "
                        "malformed entry) for the number of processors "
                        "selected. Exiting.");
                    exit(1);
                }
            }
        } else {
            messager.error(
                "[main::main]: Random seed file 'seedList' not found. "
                "Exiting.");
            exit(1);
        }
        fin.close();
        param->run.randomSeed = seedList[rank];
        random->init_genrand64(seedList[rank]);
        random->gslRandomInit(seedList[rank]);
        messager << "[main::main]: Random seed on rank " << rank << " = "
                 << seedList[rank] << " read from list.";
        messager.flush("info");
    }
}

// Creates the device of the run (IPGLASMA_DEVICE), if any, at the first call
// (later calls reuse it), reports it and checks that the stages of these
// parameters that run on it can use its FFT.
void setUpDevice(Parameters *param, PrettyOstream &messager) {
    // the device of the run (IPGLASMA_DEVICE), if any: created here, so
    // that a wrong setting stops the run before the first event
    try {
        const auto deviceStart = std::chrono::steady_clock::now();
        if (ipgdev::Backend *device = ipgdev::runBackend()) {
            const std::chrono::duration<double> deviceSetup =
                std::chrono::steady_clock::now() - deviceStart;
            const ipgdev::Config &deviceConfig = ipgdev::runConfig();
            messager << "[main::main]: Device " << device->name() << ": "
                     << device->description()
                     << "; on it:"
                     << (deviceConfig.wilsonLines ? " Wilson-lines" : "")
                     << (deviceConfig.jimwlk ? " JIMWLK" : "")
                     << (deviceConfig.yangMills ? " Yang-Mills" : "")
                     << (deviceConfig.gaugeFix ? " gauge-fixing" : "")
                     << (deviceConfig.chargesOnDevice
                             ? "; random numbers drawn on the device."
                         : deviceConfig.noiseOnDevice
                             ? "; JIMWLK noise drawn on the device, color "
                               "charges on the host."
                             : "; random numbers drawn on the host.");
            messager.flush("info");
            // for OpenCL this includes compiling the kernels
            messager << "[main::main]: The device was set up in "
                     << deviceSetup.count() << " s.";
            messager.flush("info");
            if (device->singlePrecision()) {
                messager << "[main::main]: The device computes in single "
                            "precision: the fields it evolves are accurate "
                            "to about 1e-6, not 1e-15 (see README.md, GPU).";
                messager.flush("warning");
            }
            if (param->jimwlk.enabled && deviceConfig.jimwlk
                && !device->fftAvailable(param->lattice.size)) {
                messager << "[main::main]: The FFT of the device needs an "
                            "even lattice size with prime factors up to 32; "
                            "size = "
                         << param->lattice.size << " is not. Exiting.";
                messager.flush("error");
                exit(1);
            }
        }
    } catch (const std::exception &e) {
        messager << "[main::main]: " << e.what() << ". Exiting.";
        messager.flush("error");
        exit(1);
    }
}

// One event: everything between Profiler beginEvent and endEvent.
void runEvent(Parameters *param, Random *random, int rank, int size, int iev,
              int nev, double inputQsMuRatio, int &h5Flag) {
    PrettyOstream messager;
    param->colorCharge.QsMuRatio = inputQsMuRatio;
    const int profiler_event_id = rank + iev * size;
    ipg::Profiler::instance().beginEvent(profiler_event_id);

    messager << "[main::main]: Generating event " << iev + 1 << " out of "
             << nev << " ...";
    messager.flush("info");
    // welcome
    if (rank == 0) display_logo();

    if (param->subnucleon.subNucleonParamType > 0) {
        IPG_PROFILE_SCOPE("initialization.subnucleon_parameters");
        // sample the sub-nucleon parameters from the posterior distribution
        int iSubNucleonParamSet = param->subnucleon.subNucleonParamSet;
        if (iSubNucleonParamSet == -1) {
            iSubNucleonParamSet =
                static_cast<int>(random->genrand64_int63() % 2147483647ULL);
        }
        param->setParamsWithPosteriorParameterSet(
            param->subnucleon.subNucleonParamType, iSubNucleonParamSet);
    }

    // initialize helper class objects

    param->event.eventId = rank + iev * size;
    param->event.success = 0;

    {
        IPG_PROFILE_SCOPE("parameters.write");
        writeparams(param);
    }

    int nn[2];
    nn[0] = param->lattice.size;
    nn[1] = param->lattice.size;

    stringstream strup_name;
    strup_name << "usedParameters" << param->event.eventId << ".dat";
    string up_name;
    up_name = strup_name.str();
    ofstream fout1(up_name.c_str(), std::ios::app);
    fout1 << "# Random seed used on rank " << rank << ": "
          << param->run.randomSeed << endl;
    fout1.close();

    // initialize init object
    Init init(nn);

    // initialize group
    Group group;

    // initialize Glauber class
    messager << "[main::main]: Init Glauber on rank " << param->run.MPIRank
             << " ... ";
    messager.flush("info");
    Glauber glauber;
    {
        IPG_PROFILE_SCOPE("glauber.initialize");
        glauber.initGlauber(
            param->collision.sigmaNN, param->collision.target,
            param->collision.projectile, param->event.b,
            param->nucleus.useInputWSParams, param->nucleus.radiusWS,
            param->nucleus.diffusenessWS, param->nucleus.beta2,
            param->nucleus.beta3, param->nucleus.beta4,
            param->nucleus.gamma, param->nucleus.forceDMin,
            param->nucleus.dMin, param->nucleus.deltaRnp,
            param->nucleus.deltaAnp, 100);
    }

    // initialize evolution object
    Evolution evolution(nn);

    // Keep the lattice lifetime inside this block so destruction is timed
    // before the per-event profile is written.
    {
        // allocate lattice; a constant color-charge density models an
        // infinite target, whose periodic Wilson lines (from the FFT
        // Poisson solve) get a periodic lattice
        Lattice lat(param, param->lattice.size, latticeBoundary(*param));
        messager.info("[main::main]: Lattice generated.");

        param->event.success = 0;

        // initialize U-fields on the lattice
        InitializationMethod init_method;
        if (param->wilsonLines.readInitialWilsonLines == 0) {
            init_method = InitializationMethod::SampleColorCharges;
        } else {
            init_method = (param->wilsonLines.readInitialWilsonLines == 1)
                              ? InitializationMethod::ReadWlineText
                              : InitializationMethod::ReadWlineBinary;
        }
        // First generate the V
        init.init(&lat, param, random, &glauber, init_method);

        if (param->jimwlk.enabled) {
            messager.info("[main::main]: Start JIMWLK");
            JIMWLK jimwlkSolver(*param, &group, &lat, random);
            jimwlkSolver.evolution();
            messager.info("[main::main]: Finish JIMWLK");

            // Store final Wilson lines after JIMWLK evolution
            if (param->wilsonLines.writeWilsonLines > 0) {
                WilsonLineIO io;
                io.write(
                    &lat, param, NucleusRole::Projectile,
                    param->colorCharge.projectileX);
                io.write(
                    &lat, param, NucleusRole::Target,
                    param->colorCharge.targetX);
            }
        }

        if (param->evolution.runEvolution) {
            // init.init() accepted the collision (impact parameter,
            // Npart, Ncoll, ...) before building the Wilson lines
            init.shiftFieldsWithImpactParameter(&lat, param);
            ForwardLightCone(&group).initialize(&lat, param);
            messager.info("[main::main]: Start CYM evolution");
            // do the CYM evolution of the initialized fields using
            // parmeters in param
            evolution.run(&lat, &group, param);
        }

        messager.info("[main::main]: One event finished");
        if (param->output.writeOutputsToHDF5) {
            IPG_PROFILE_SCOPE("output.hdf5_collect_event");
            int status = 0;
            stringstream h5output_filename;
            h5output_filename << "RESULTS_rank" << rank;
            stringstream collect_command;
            collect_command
                << "python3 \"" << IPGLASMA_HDF5_SCRIPT << "\" ."
                << " --output_filename " << h5output_filename.str()
                << " --event_id " << param->event.eventId;
            status = system(collect_command.str().c_str());
            if (status == 0) {
                messager << "[main::main]: Collected this event's "
                            "output into an HDF5 file.";
                messager.flush("info");
            } else {
                messager << "[main::main]: combine_events_into_hdf5.py "
                            "exited with status "
                         << status
                         << " while collecting this event's "
                            "output.";
                messager.flush("warning");
            }
            h5Flag = 1;
        }

        {
            IPG_PROFILE_SCOPE("correctness.fingerprint");
            ipg::writeLatticeFingerprint(&lat, rank, param->event.eventId);
        }
    }  // lattice lifetime

    ipg::Profiler::instance().endEvent();
}

// "ipglasma --batch <list>": <list> holds directories, one per line (empty
// lines and lines starting with # are skipped). Each directory gets exactly
// the run "cd <dir>; ipglasma input 1 >> log.txt 2>&1" would give it: its
// parameters are read from <dir>/input, its random generator is seeded from
// them as in a run of its own, its outputs are written in <dir> and its
// messages appended to <dir>/log.txt. Only the process, the device
// (IPGLASMA_DEVICE) and its set-up are shared, which saves their start-up
// for every directory but the first. The directories are run one after
// another; an error in one ends the run as it would end a run of its own
// (exit status 1): the directories before it are complete, it and those after
// it are not. One line per finished directory goes to the standard output:
// "[batch] done <i>/<n> <dir> <seconds> s". Not with MPI on more than one
// process, nor with writeOutputsToHDF5.
int runBatch(const std::string &listFile, int rank, int size) {
    PrettyOstream messager;
    if (size != 1) {
        if (rank == 0) {
            messager.error("[main::runBatch]: --batch runs on one MPI "
                           "process only. Exiting.");
        }
        return 1;
    }
    std::vector<std::string> dirs;
    {
        ifstream in(listFile.c_str());
        if (!in) {
            messager << "[main::runBatch]: cannot read the list \"" << listFile
                     << "\". Exiting.";
            messager.flush("error");
            return 1;
        }
        std::string line;
        while (std::getline(in, line)) {
            const std::size_t a = line.find_first_not_of(" \t\r");
            if (a == std::string::npos || line[a] == '#') continue;
            const std::size_t b = line.find_last_not_of(" \t\r");
            dirs.push_back(line.substr(a, b - a + 1));
        }
    }
    char cwdBuffer[4096];
    if (getcwd(cwdBuffer, sizeof(cwdBuffer)) == NULL) {
        messager.error("[main::runBatch]: cannot read the working directory. "
                       "Exiting.");
        return 1;
    }
    const std::string startDir = cwdBuffer;
    // the standard output and error of the batch, restored after each
    // directory (whose messages go to its log.txt)
    std::cout.flush();
    std::cerr.flush();
    fflush(stdout);
    fflush(stderr);
    const int batchOut = dup(STDOUT_FILENO);
    const int batchErr = dup(STDERR_FILENO);
    const std::function<void()> restore = [&]() {
        std::cout.flush();
        std::cerr.flush();
        fflush(stdout);
        fflush(stderr);
        dup2(batchOut, STDOUT_FILENO);
        dup2(batchErr, STDERR_FILENO);
        if (chdir(startDir.c_str()) != 0) {
            std::cerr << "[Error] [main::runBatch]: cannot return to "
                      << startDir << std::endl;
            exit(1);
        }
    };
    {
        PrettyOstream m;
        m << "[main::runBatch]: " << dirs.size() << " directories from \""
          << listFile << "\".";
        m.flush("info");
    }
    // messages of a directory go to its log.txt; false if it cannot be
    // opened or the directory entered
    const auto enter = [&](const std::string &dir) {
        const std::string log = dir + "/log.txt";
        const int fd = open(log.c_str(), O_WRONLY | O_CREAT | O_APPEND, 0644);
        if (fd < 0 || chdir(dir.c_str()) != 0) {
            if (fd >= 0) close(fd);
            messager << "[main::runBatch]: cannot open " << log
                     << " or enter the directory. Exiting.";
            messager.flush("error");
            return false;
        }
        std::cout.flush();
        fflush(stdout);
        dup2(fd, STDOUT_FILENO);
        dup2(fd, STDERR_FILENO);
        close(fd);
        return true;
    };
    // Directories in a row that only build and write Wilson lines from
    // sampled color charges and differ only in QsMuRatio (and where they
    // write), e.g. the large-x lines of a 3+1D event, are run together
    // (Init::initRatios()): the nucleons, the color charge density and the
    // Gaussian numbers are made once. IPGLASMA_BATCH_GROUP=0 switches this
    // off; IPGLASMA_BATCH_GROUP_MAX (default 32) is the most directories run
    // together (each keeps its Wilson lines on the device meanwhile, 92 MB
    // on an 800^2 lattice).
    const char *groupEnv = getenv("IPGLASMA_BATCH_GROUP");
    const bool grouping = !(groupEnv && std::string(groupEnv) == "0");
    std::size_t groupMax = 32;
    if (const char *gm = getenv("IPGLASMA_BATCH_GROUP_MAX")) {
        groupMax = static_cast<std::size_t>(std::max(1, atoi(gm)));
    }
    std::vector<std::string> keys(dirs.size());
    if (grouping) {
        for (std::size_t k = 0; k < dirs.size(); k++) {
            keys[k] = ratioGroupKey(dirs[k] + "/input");
        }
    }
    for (std::size_t k = 0; k < dirs.size(); k++) {
        std::size_t end = k + 1;
        if (!keys[k].empty()) {
            while (end < dirs.size() && end - k < groupMax
                   && keys[end] == keys[k]) {
                end++;
            }
        }
        if (end - k >= 2) {
            const int status = runRatioGroup(
                dirs, k, end, listFile, rank, size, enter, restore);
            if (status < 0) return 1;      // an error
            if (status > 0) {              // done together
                k = end - 1;
                continue;
            }
            // not such directories after all: one by one
        }
        const std::string &dir = dirs[k];
        const auto start = std::chrono::steady_clock::now();
        if (!enter(dir)) return 1;
        {
            PrettyOstream m;
            m.info("[main::main]: " + versionString());
            m << "[main::runBatch]: directory " << k + 1 << " of "
              << dirs.size() << " of the batch \"" << listFile << "\".";
            m.flush("info");
        }
        Parameters paramStorage;
        Parameters *param = &paramStorage;
        param->run.MPIRank = rank;
        param->run.MPISize = size;
        param->run.eventsPerRank = 1;
        if (!readInputFile(param, "input", rank)) {
            restore();
            messager << "[main::runBatch]: invalid input in " << dir
                     << ". Exiting.";
            messager.flush("error");
            return 1;
        }
        if (param->output.writeOutputsToHDF5) {
            PrettyOstream m;
            m.error("[main::runBatch]: writeOutputsToHDF5 is not supported "
                    "with --batch. Exiting.");
            restore();
            return 1;
        }
        const double inputQsMuRatio = param->colorCharge.QsMuRatio;
        Random randomStorage;
        Random *random = &randomStorage;
        PrettyOstream m;
        seedRandom(param, random, rank, size, m);
        setUpDevice(param, m);
        int h5Flag = 0;
        runEvent(param, random, rank, size, 0, 1, inputQsMuRatio, h5Flag);
        restore();
        const std::chrono::duration<double> elapsed =
            std::chrono::steady_clock::now() - start;
        std::cout << "[batch] done " << k + 1 << "/" << dirs.size() << " "
                  << dir << " " << elapsed.count() << " s" << std::endl;
    }
    close(batchOut);
    close(batchErr);
    return 0;
}

// The input file without the lines of QsMuRatio and wilsonLinePath (and
// comments, blank lines and spacing): directories with the same key differ
// only in these. Empty if the file cannot be read.
std::string ratioGroupKey(const std::string &inputFile) {
    ifstream in(inputFile.c_str());
    if (!in) return "";
    std::string line, key;
    while (std::getline(in, line)) {
        const std::size_t c = line.find('#');
        if (c != std::string::npos) line.erase(c);
        std::istringstream tokens(line);
        std::string word, name;
        std::vector<std::string> words;
        while (tokens >> word) words.push_back(word);
        if (words.empty()) continue;
        if (words[0] == "QsMuRatio" || words[0] == "wilsonLinePath") continue;
        for (const std::string &w : words) key += w + " ";
        key += "\n";
    }
    return key;
}

// Directories dirs[first..end) whose inputs differ only in QsMuRatio and
// wilsonLinePath, run together (Init::initRatios()) if they only build and
// write Wilson lines from sampled color charges: 1 if done, 0 if they are
// not such runs (the caller runs them one by one), -1 on an error.
int runRatioGroup(
    const std::vector<std::string> &dirs, std::size_t first, std::size_t end,
    const std::string &listFile, int rank, int size,
    const std::function<bool(const std::string &)> &enter,
    const std::function<void()> &restore) {
    PrettyOstream messager;
    const auto start = std::chrono::steady_clock::now();
    const std::size_t n = end - first;
    std::vector<std::unique_ptr<Parameters>> storage;
    std::vector<Parameters *> params;
    for (std::size_t j = first; j < end; j++) {
        storage.emplace_back(new Parameters());
        Parameters *p = storage.back().get();
        p->run.MPIRank = rank;
        p->run.MPISize = size;
        p->run.eventsPerRank = 1;
        if (!enter(dirs[j])) return -1;
        const bool ok = readInputFile(p, "input", rank);
        restore();
        if (!ok) return 0;          // reported again when run on its own
        params.push_back(p);
    }
    const Parameters *p0 = params.front();
    bool eligible = !p0->evolution.runEvolution && !p0->jimwlk.enabled
                    && p0->wilsonLines.readInitialWilsonLines == 0
                    && p0->wilsonLines.writeWilsonLines > 0
                    && p0->collision.useNucleus
                    && !p0->colorCharge.useFluctuatingX
                    && !p0->output.writeWilsonLineSnapshot
                    && p0->subnucleon.subNucleonParamType <= 0
                    && !p0->output.writeOutputsToHDF5
                    && !p0->random.useSeedList && p0->random.seed >= 0;
    for (const Parameters *p : params) {
        eligible = eligible && p->colorCharge.QsMuRatio > 0.;
    }
    if (!eligible) return 0;

    if (!enter(dirs[first])) return -1;
    {
        PrettyOstream m;
        m.info("[main::main]: " + versionString());
        m << "[main::runBatch]: directories " << first + 1 << " to " << end
          << " of " << dirs.size() << " of the batch \"" << listFile
          << "\" together: the same nucleons and color charges, g^2 mu "
             "scaled with QsMuRatio (Init::initRatios()).";
        m.flush("info");
    }
    Parameters *param = params.front();
    Random randomStorage;
    Random *random = &randomStorage;
    seedRandom(param, random, rank, size, messager);
    setUpDevice(param, messager);
    ipg::Profiler::instance().beginEvent(0);
    // what runEvent() writes for each event
    for (std::size_t j = 0; j < n; j++) {
        Parameters *p = params[j];
        p->event.eventId = 0;
        p->event.success = 0;
        if (chdir(dirs[first + j].c_str()) != 0) {
            restore();
            return -1;
        }
        {
            IPG_PROFILE_SCOPE("parameters.write");
            writeparams(p);
        }
        ofstream fout1("usedParameters0.dat", std::ios::app);
        fout1 << "# Random seed used on rank " << rank << ": "
              << param->run.randomSeed << endl;
        fout1 << "# Wilson lines made together with " << dirs[first]
              << " (ipglasma --batch)" << endl;
    }
    if (chdir(dirs[first].c_str()) != 0) {
        restore();
        return -1;
    }
    {
        int nn[2] = {param->lattice.size, param->lattice.size};
        Init init(nn);
        Glauber glauber;
        {
            IPG_PROFILE_SCOPE("glauber.initialize");
            glauber.initGlauber(
                param->collision.sigmaNN, param->collision.target,
                param->collision.projectile, param->event.b,
                param->nucleus.useInputWSParams, param->nucleus.radiusWS,
                param->nucleus.diffusenessWS, param->nucleus.beta2,
                param->nucleus.beta3, param->nucleus.beta4,
                param->nucleus.gamma, param->nucleus.forceDMin,
                param->nucleus.dMin, param->nucleus.deltaRnp,
                param->nucleus.deltaAnp, 100);
        }
        Lattice lat(param, param->lattice.size, latticeBoundary(*param));
        init.initRatios(&lat, params, random, &glauber);
    }
    ipg::Profiler::instance().endEvent();
    restore();
    for (std::size_t j = 1; j < n; j++) {
        ofstream note((dirs[first + j] + "/log.txt").c_str(), std::ios::app);
        note << "[Info] [main::runBatch]: " << versionString()
             << "; this directory's Wilson lines were made together with "
             << dirs[first] << " (the same nucleons and color charges, g^2 "
                "mu scaled with QsMuRatio = "
             << params[j]->colorCharge.QsMuRatio
             << "); its messages are in " << dirs[first] << "/log.txt."
             << endl;
    }
    const std::chrono::duration<double> elapsed =
        std::chrono::steady_clock::now() - start;
    for (std::size_t j = first; j < end; j++) {
        std::cout << "[batch] done " << j + 1 << "/" << dirs.size() << " "
                  << dirs[j] << " " << elapsed.count() / n << " s" << std::endl;
    }
    return 1;
}
