#ifndef BRANCH_LTAGE_H
#define BRANCH_LTAGE_H

#include <array>
#include <vector>
#include <bitset>
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <unordered_map>
#include <list>

#include "modules.h"
#include "msl/fwcounter.h"

class ltage : public champsim::modules::branch_predictor
{
private:
    // Configuration - based on the paper
    struct Config {
        // TAGE configuration
        int num_components = 13;          // 13 components total
        int base_table_size = 16384;      // 16K prediction + 4K hysteresis
        int entries_per_table = 1024;     // Default entries per table
        double alpha = 1.5;               // Geometric series base
        int L1 = 4;                       // Minimum history length
        int max_history = 640;            // Maximum history length
        
        // Tag widths per component (from Table 1)
        int tag_widths[12] = {7, 8, 9, 10, 10, 11, 12, 13, 14, 15, 15, 15};
        
        // Table sizes per component (from Table 1)
        int table_sizes[12] = {1024, 2048, 2048, 2048, 1024, 1024, 1024, 512, 512, 512, 512, 512};
        
        // Loop predictor configuration
        int loop_table_size = 256;
        int loop_associativity = 4;
        int loop_confidence_threshold = 3;   // 3 consecutive same iterations
        int loop_iteration_bits = 14;
        int loop_age_bits = 8;
        
        // History management
        int path_history_bits = 16;
        int use_alt_on_na_counter_bits = 4;
    } cfg;

    // TAGE entry structure
    struct TaggedEntry {
        int8_t ctr;       // 3-bit counter: -4 to 3
        uint16_t tag;     // Partial tag (varies by component)
        uint8_t u;        // 2-bit useful counter
        
        TaggedEntry() : ctr(0), tag(0), u(0) {}
    };

    // Bimodal entry (with shared hysteresis)
    struct BimodalEntry {
        uint8_t ctr;      // 2-bit counter
        uint8_t hysteresis; // Shared hysteresis bit
        
        BimodalEntry() : ctr(2), hysteresis(0) {}
    };

    // Loop predictor entry
    struct LoopEntry {
        uint64_t pc;                    // Branch PC (tag)
        uint32_t past_iteration_count;  // 14 bits
        uint32_t current_iteration_count; // 14 bits
        uint16_t partial_tag;           // 14 bits
        int8_t confidence;              // 2-bit confidence
        uint8_t age;                    // 8-bit age
        bool valid;                     // Entry valid
        
        LoopEntry() : pc(0), past_iteration_count(0), current_iteration_count(0),
                     partial_tag(0), confidence(0), age(0), valid(false) {}
    };

    // TAGE tables
    std::vector<BimodalEntry> bimodal_table;
    std::vector<std::vector<TaggedEntry>> tagged_tables;
    std::vector<int> history_lengths;
    std::vector<int> tag_widths;
    std::vector<int> table_sizes;

    // Loop predictor
    std::vector<std::vector<LoopEntry>> loop_table;  // 256 entries, 4-way
    std::unordered_map<uint64_t, int> pc_to_loop_entry;  // PC -> set/way

    // History vectors (user and kernel)
    std::bitset<640> user_global_history;   // 640-bit user history
    std::bitset<640> kernel_global_history; // 640-bit kernel history
    uint64_t user_path_history = 0;         // 16-bit user path
    uint64_t kernel_path_history = 0;       // 16-bit kernel path
    
    bool in_kernel_mode = false;

    // USE_ALT_ON_NA counter (4-bit signed)
    int8_t use_alt_on_na_counter = 0;

    // Statistics
    uint64_t predictions = 0;
    uint64_t tag_hits = 0;
    uint64_t base_used = 0;
    uint64_t allocations = 0;
    uint64_t loop_predictions = 0;
    uint64_t loop_correct = 0;

    // State
    uint64_t reset_counter = 0;
    bool reset_msb_phase = true;
    uint8_t pseudo_random_counter = 0;  // 2-bit for allocation

    // Helper functions - TAGE
    uint64_t get_history_bits(int length, bool kernel = false);
    uint64_t hash_combine(uint64_t pc, uint64_t history, uint64_t path, int length);
    uint64_t compute_index(uint64_t pc, uint64_t history, uint64_t path, int component);
    uint64_t compute_tag(uint64_t pc, uint64_t history, uint64_t path, int component);
    void find_hits(uint64_t pc, uint64_t history, uint64_t path, 
                   std::vector<int>& hits, std::vector<int>& hit_indices);
    void allocate_entry(int component, int index, uint64_t tag);
    int get_alternate_component(const std::vector<int>& hits);
    bool is_entry_weak(int component, int index);
    void periodic_reset();
    uint8_t get_pseudo_random();
    
    // Helper functions - Loop predictor
    void detect_loop(uint64_t pc, bool taken);
    bool predict_loop(uint64_t pc);
    void update_loop(uint64_t pc, bool taken);
    int find_loop_entry(uint64_t pc);
    bool is_loop_confidence_high(int entry_idx);
    void update_loop_age(int entry_idx, bool used, bool valid);
    void allocate_loop_entry(uint64_t pc, uint32_t iteration_count);
    bool is_loop_branch(uint64_t pc);
    
    // Helper functions - General
    bool is_kernel_address(uint64_t pc);
    void initialize_predictor();

public:
    // Constructor
    ltage(O3_CPU* cpu) : champsim::modules::branch_predictor(cpu) {
        initialize_predictor();
    }

    // Required interface
    bool predict_branch(champsim::address ip);
    void last_branch_result(champsim::address ip, champsim::address branch_target, 
                           bool taken, uint8_t branch_type);
    
    void print_stats();
    void print_config();
};

#endif
