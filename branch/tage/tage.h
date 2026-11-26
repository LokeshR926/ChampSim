#ifndef BRANCH_TAGE_H
#define BRANCH_TAGE_H

#include <array>
#include <vector>
#include <bitset>
#include <cmath>
#include <algorithm>
#include <cstdint>

#include "modules.h"
#include "msl/fwcounter.h"

class tage : public champsim::modules::branch_predictor
{
private:
    // Configuration
    struct Config {
        int num_components = 8;
        int base_table_size = 8192;
        int tag_width = 11;
        int entries_per_table = 512;
        double alpha = 2.0;
        int L1 = 5;
        int max_history = 130;
    } cfg;

    struct TaggedEntry {
        int8_t ctr;       // 3-bit counter: -4 to 3
        uint16_t tag;     // partial tag
        uint8_t u;        // useful counter: 0-3
        
        TaggedEntry() : ctr(0), tag(0), u(0) {}
    };

    struct BimodalEntry {
        uint8_t ctr;      // 2-bit counter: 0-3
        
        BimodalEntry() : ctr(2) {}  // weakly taken
    };

    // Tables
    std::vector<BimodalEntry> bimodal_table;
    std::vector<std::vector<TaggedEntry>> tagged_tables;
    std::vector<int> history_lengths;

    // History (like gshare)
    std::bitset<256> global_history;
    uint64_t path_history = 0;

    // Statistics
    uint64_t predictions = 0;
    uint64_t tag_hits = 0;
    uint64_t base_used = 0;
    uint64_t allocations = 0;

    // State
    uint64_t reset_counter = 0;
    bool reset_msb_phase = true;
    uint64_t lfsr_state = 0x123456789ABCDEF0ULL;

    // Helper functions
    uint64_t get_history_bits(int length);
    uint64_t hash_combine(uint64_t pc, uint64_t history, int length);
    uint64_t compute_index(uint64_t pc, uint64_t history, uint64_t path, int component);
    uint64_t compute_tag(uint64_t pc, uint64_t history, uint64_t path, int component);
    void find_hits(uint64_t pc, std::vector<int>& hits, std::vector<int>& hit_indices);
    void allocate_entry(int component, int index, uint64_t tag);
    int get_alternate_component(const std::vector<int>& hits);
    void periodic_reset();
    uint64_t lfsr();
    
    void initialize_predictor();

public:
    // Constructor - takes O3_CPU* parameter
    tage(O3_CPU* cpu) : champsim::modules::branch_predictor(cpu) {
        initialize_predictor();
    }

    // Required interface
    bool predict_branch(champsim::address ip);
    void last_branch_result(champsim::address ip, champsim::address branch_target, bool taken, uint8_t branch_type);
    
    void print_stats();
    void print_config();
};

#endif
