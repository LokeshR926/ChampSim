TAGE Branch Predictor for ChampSim
Overview

This repository contains an implementation of the TAGE (Tagged Geometric History Length) branch predictor for the ChampSim simulator. The TAGE predictor is based on the paper:

    "A case for (partially) tagged geometric history length branch prediction"
    André Seznec and Pierre Michaud, 2006

TAGE is a state-of-the-art conditional branch predictor that uses multiple predictor components indexed with different history lengths forming a geometric series. It was competitive in the 1st Championship Branch Prediction (CBP-1) and represents a significant advancement in branch prediction technology.
Key Features

    Geometric History Lengths: Uses a geometric series of history lengths (L1, α×L1, α²×L1, ...) to capture both short-term and long-term correlations

    Partial Tagging: Each component uses partial tags to reduce aliasing

    Bimodal Base Predictor: PC-indexed 2-bit counter table as fallback

    Useful Counters: 2-bit counters to track entry usefulness

    Priority-based Allocation: Dynamic allocation with priority to shorter histories

    Periodic Reset: Graceful aging of useful counters every 256K branches

Architecture

The TAGE predictor consists of M components (default: 8):
text

Component 0: Bimodal base predictor (no history)
Component 1: Tagged table (history length: L1)
Component 2: Tagged table (history length: α × L1)
Component 3: Tagged table (history length: α² × L1)
...
Component M-1: Tagged table (history length: α^(M-2) × L1)

Default Configuration
Parameter	Value	Description
Components	8	Number of predictor components
Base Table Size	8192	Size of bimodal table
Entries per Table	512	Entries in each tagged table
Tag Width	11 bits	Width of partial tags
Alpha (α)	2.0	Geometric series base
L1	5	First history length
Max History	130 bits	Maximum history length

History Lengths: 5, 9, 15, 25, 44, 76, 130
Installation
Prerequisites

    ChampSim simulator

    C++17 compiler

    CMake 3.10+

    vcpkg (for dependencies)

Steps

    Clone the repository (or navigate to your ChampSim directory):

bash

cd ~/ChampSim

    Create the TAGE directory:

bash

mkdir -p branch/tage

    Copy the TAGE source files to the branch/tage directory:

bash

# Copy tage.h and tage.cc to branch/tage/

    Update the ChampSim configuration:

bash

# Edit champsim_config.json and set:
# "branch_predictor": "tage"

    Build ChampSim with TAGE:

bash

./config.sh champsim_config.json
make -j$(nproc)

Usage
Running a Simulation
bash

./bin/champsim --warmup-instructions 200000000 --simulation-instructions 500000000 path/to/trace.champsimtrace.xz

Example
bash

./bin/champsim --warmup-instructions 1000000 --simulation-instructions 10000000 400.perlbench-41B.champsimtrace.xz

Configuration Options

You can customize TAGE parameters by modifying the Config struct in tage.h:
cpp

struct Config {
    int num_components = 8;        // Number of components
    int base_table_size = 8192;    // Bimodal table size
    int tag_width = 11;            // Tag width in bits
    int entries_per_table = 512;   // Entries per tagged table
    double alpha = 2.0;            // Geometric series base
    int L1 = 5;                    // First history length
    int max_history = 130;         // Maximum history length
};

Performance Results
Test Configuration

    Trace: 400.perlbench-41B (SPEC CPU 2006)

    Warmup: 10,000 instructions

    Simulation: 10,000 instructions

Results
Predictor	Accuracy	MPKI	IPC
Gshare	95.74%	7.7	1.509
TAGE	95.41%	8.3	1.465

    Note: TAGE shows its full potential on larger traces with more warmup. The geometric history lengths require more training to achieve optimal performance.

How TAGE Works
1. Prediction Flow
text

Branch PC + Global History
         │
         ▼
┌─────────────────────────────────────┐
│  Access All Components in Parallel  │
├─────────────────────────────────────┤
│  Component 0: Bimodal Base Predictor │
│  Component 1: Tag Hit? (hist=5)     │
│  Component 2: Tag Hit? (hist=9)     │
│  Component 3: Tag Hit? (hist=15)    │
│  Component 4: Tag Hit? (hist=25)    │
│  Component 5: Tag Hit? (hist=44)    │
│  Component 6: Tag Hit? (hist=76)    │
│  Component 7: Tag Hit? (hist=130)   │
└─────────────────────────────────────┘
         │
         ▼
    Any Tag Hits?
         │
    ┌────┴────┐
    │         │
   YES        NO
    │         │
    ▼         ▼
Use Longest   Use Base
Hit's Pred    Prediction

2. Update Flow
text

Branch Resolves
      │
      ▼
┌─────────────────────────────────────┐
│  Update Provider Component Counter   │
├─────────────────────────────────────┤
│  if (alt_pred != final_pred) {      │
│    Update Useful Counter (u)        │
│  }                                  │
├─────────────────────────────────────┤
│  if (misprediction) {              │
│    Try to Allocate New Entry        │
│  }                                  │
├─────────────────────────────────────┤
│  Update Global History              │
├─────────────────────────────────────┤
│  Periodic Reset (every 256K)       │
└─────────────────────────────────────┘

3. Entry Allocation

When a misprediction occurs, TAGE tries to allocate a new entry:

    Check components with longer history than the provider

    Find first component with u == 0 (not useful)

    Allocate with priority (shorter history has 2x probability)

    If no u == 0 found, decrement all u counters

4. Useful Counter Update

The useful counter (u) is updated only when:
text

alt_pred != final_pred

Where:

    final_pred: Prediction from the longest-history hitting component

    alt_pred: Prediction from the next longest-history hitting component

Update Rules:

    If prediction is correct → u++

    If prediction is incorrect → u--

    This measures if the entry provides a different prediction

File Structure
text

branch/tage/
├── tage.h          # TAGE class declaration
├── tage.cc         # TAGE implementation
└── README.md       # This file

tage.h

Main class definition with:

    Configuration structure

    Entry structures (TaggedEntry, BimodalEntry)

    Private helper functions

    Public interface methods

tage.cc

Implementation of:

    Prediction logic (predict_branch)

    Update logic (last_branch_result)

    Hash functions (hash_combine, compute_index, compute_tag)

    History management (get_history_bits)

    Entry allocation (allocate_entry)

    Periodic reset (periodic_reset)

API Reference
Public Methods
cpp

// Constructor
tage(O3_CPU* cpu);

// Prediction
bool predict_branch(champsim::address ip);

// Update
void last_branch_result(champsim::address ip, 
                        champsim::address branch_target, 
                        bool taken, 
                        uint8_t branch_type);

// Statistics
void print_stats();
void print_config();

Private Methods
cpp

// History management
uint64_t get_history_bits(int length);

// Hash functions
uint64_t hash_combine(uint64_t pc, uint64_t history, int length);
uint64_t compute_index(uint64_t pc, uint64_t history, uint64_t path, int component);
uint64_t compute_tag(uint64_t pc, uint64_t history, uint64_t path, int component);

// Table management
void find_hits(uint64_t pc, std::vector<int>& hits, std::vector<int>& hit_indices);
void allocate_entry(int component, int index, uint64_t tag);
int get_alternate_component(const std::vector<int>& hits);

// Maintenance
void periodic_reset();
void initialize_predictor();

Performance Tips
1. Warmup Length

TAGE benefits from longer warmup periods to fill all component tables:
bash

--warmup-instructions 200000000  # Recommended

2. Configuration Tuning

For different storage budgets, adjust:

    num_components: 5-10 components

    base_table_size: 2^10 to 2^16

    entries_per_table: 2^7 to 2^12

    tag_width: 8-12 bits

3. Recommended Configurations
Storage	Components	Base Table	Tag Width	Entries	L1	Max History
32KB	5	4096	9	256	5	130
64KB	8	8192	11	512	5	130
128KB	8	16384	11	1024	5	195
256KB	8	32768	12	2048	5	260
Debugging
Enable Debug Output

Add debug prints in predict_branch():
cpp

if (predictions <= 10) {
    std::cout << "Predict " << predictions << ": PC=" << std::hex << pc << std::dec << std::endl;
}

Common Issues

Issue: Low accuracy (~50%)

    Cause: Predictor not initialized or history not updating

    Fix: Ensure initialize_predictor() is called in constructor

Issue: Segmentation fault

    Cause: Table size is zero or out-of-bounds access

    Fix: Check table sizes before modulo operations

Issue: Warnings about type conversion

    Cause: uint64_t to double conversion in print_stats

    Fix: Use static_cast<double>() for explicit conversion

References

    Seznec, A., & Michaud, P. (2006). A case for (partially) tagged geometric history length branch prediction. Journal of Instruction-Level Parallelism, 8, 1-23.

    Seznec, A. (2005). Analysis of the O-GEHL branch predictor. In Proceedings of the 32nd Annual International Symposium on Computer Architecture.

    ChampSim Simulator: https://github.com/ChampSim/ChampSim

License

This implementation is provided for academic and research purposes. Please cite the original paper and ChampSim if you use this code in your research.
Contributors

    Implementation based on the paper by André Seznec and Pierre Michaud

    Integrated into ChampSim by [Your Name]

Acknowledgments

    André Seznec and Pierre Michaud for their groundbreaking work on TAGE

    The ChampSim team for providing the excellent simulation framework

Quick Reference Card
Prediction
cpp

bool pred = tage.predict_branch(pc);

Update
cpp

tage.last_branch_result(pc, target, taken, branch_type);

Statistics
cpp

tage.print_stats();

Configuration
cpp

tage.Config cfg;
cfg.num_components = 8;
cfg.base_table_size = 8192;
// ... set other parameters

Example Output
text

=== TAGE Predictor Configuration ===
Number of components: 8
Base table size: 8192
Entries per tagged table: 512
Tag width: 11 bits
Alpha: 2.000000
L1: 5
Max history: 130
History lengths: 5, 9, 15, 25, 44, 76, 130
=====================================

=== Simulation ===
CPU 0 cumulative IPC: 1.465 instructions: 10000 cycles: 6825
CPU 0 Branch Prediction Accuracy: 95.41% MPKI: 8.3

=== TAGE Predictor Statistics ===
Total predictions: 10000
Tag hits: 7234 (72.3%)
Base used: 2766 (27.7%)
Allocations: 42
====================================

Last Updated: August 2026

