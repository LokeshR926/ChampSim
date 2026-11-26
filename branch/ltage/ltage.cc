#include "ltage.h"
#include <iostream>
#include <iomanip>

using namespace std;

void ltage::initialize_predictor() {
    // Initialize TAGE configuration
    history_lengths.resize(cfg.num_components);
    history_lengths[0] = 0;  // Base predictor
    
    // Geometric series: L1=4, alpha=1.5
    for (int i = 1; i < cfg.num_components; i++) {
        history_lengths[i] = (int)(pow(cfg.alpha, i - 1) * cfg.L1 + 0.5);
        if (history_lengths[i] > cfg.max_history) {
            history_lengths[i] = cfg.max_history;
        }
        if (history_lengths[i] < 2) {
            history_lengths[i] = 2;
        }
    }

    // Set tag widths and table sizes from paper
    tag_widths.resize(cfg.num_components - 1);
    table_sizes.resize(cfg.num_components - 1);
    
    for (int i = 0; i < cfg.num_components - 1; i++) {
        tag_widths[i] = cfg.tag_widths[i];
        table_sizes[i] = cfg.table_sizes[i];
    }

    // Allocate TAGE tables
    bimodal_table.resize(cfg.base_table_size);
    tagged_tables.resize(cfg.num_components - 1);
    for (int i = 0; i < cfg.num_components - 1; i++) {
        tagged_tables[i].resize(table_sizes[i]);
    }

    // Initialize loop predictor (256 entries, 4-way)
    loop_table.resize(cfg.loop_table_size / cfg.loop_associativity);
    for (int i = 0; i < (int)loop_table.size(); i++) {
        loop_table[i].resize(cfg.loop_associativity);
    }

    // Reset state
    user_global_history.reset();
    kernel_global_history.reset();
    user_path_history = 0;
    kernel_path_history = 0;
    reset_counter = 0;
    reset_msb_phase = true;
    pseudo_random_counter = 0;
    use_alt_on_na_counter = 0;
    predictions = 0;
    tag_hits = 0;
    base_used = 0;
    allocations = 0;
    loop_predictions = 0;
    loop_correct = 0;

    print_config();
}

bool ltage::is_kernel_address(uint64_t pc) {
    // In ChampSim traces, kernel addresses are typically in a specific range
    // This is a simplification - in real hardware, this would use mode bits
    // For ChampSim, we check if address is in kernel space
    return (pc & 0x8000000000000000ULL) != 0;
}

uint64_t ltage::get_history_bits(int length, bool kernel) {
    uint64_t hist = 0;
    const std::bitset<640>& history = kernel ? kernel_global_history : user_global_history;
    
    for (int i = 0; i < length && i < 64; i++) {
        if (history[i]) {
            hist |= (1ULL << i);
        }
    }
    return hist;
}

uint64_t ltage::hash_combine(uint64_t pc, uint64_t history, uint64_t path, int length) {
    uint64_t hash = pc;
    
    // XOR with history using different rotations
    for (int i = 0; i < length && i < 64; i++) {
        if (history & (1ULL << i)) {
            hash ^= (hash << (i % 16 + 1));
            hash ^= (hash >> (i % 13 + 1));
        }
    }
    
    // Mix in path history
    hash ^= (path << 3) ^ (path >> 13);
    hash ^= (path << 7) ^ (path >> 17);
    
    // Final mixing
    hash ^= (hash >> 32);
    hash ^= (hash << 11);
    hash ^= (hash >> 17);
    hash ^= (hash << 7);
    hash ^= (hash >> 23);
    hash ^= (hash << 19);
    hash ^= (hash >> 13);
    
    return hash;
}

uint64_t ltage::compute_index(uint64_t pc, uint64_t history, uint64_t path, int component) {
    if (component == 0) {
        // Base predictor: PC-indexed with shared hysteresis
        return pc % bimodal_table.size();
    }
    
    int hist_len = history_lengths[component];
    uint64_t table_size = table_sizes[component - 1];
    
    uint64_t hash = hash_combine(pc, history, path, hist_len);
    
    // Fold to table size
    return hash & (table_size - 1);
}

uint64_t ltage::compute_tag(uint64_t pc, uint64_t history, uint64_t path, int component) {
    int hist_len = history_lengths[component];
    int tag_width = tag_widths[component - 1];
    
    uint64_t tag = hash_combine(pc, history, path, hist_len);
    tag ^= (tag >> 19);
    tag ^= (tag << 13);
    tag ^= (tag >> 25);
    tag ^= (tag << 7);
    tag ^= (tag >> 11);
    
    return tag & ((1ULL << tag_width) - 1);
}

void ltage::find_hits(uint64_t pc, uint64_t history, uint64_t path,
                     std::vector<int>& hits, std::vector<int>& hit_indices) {
    hits.clear();
    hit_indices.clear();
    
    for (int i = 0; i < cfg.num_components - 1; i++) {
        uint64_t idx = compute_index(pc, history, path, i + 1);
        uint64_t tag = compute_tag(pc, history, path, i + 1);
        
        if (idx < tagged_tables[i].size()) {
            if (tagged_tables[i][idx].tag == static_cast<uint16_t>(tag)) {
                hits.push_back(i + 1);
                hit_indices.push_back(static_cast<int>(idx));
            }
        }
    }
}

int ltage::get_alternate_component(const std::vector<int>& hits) {
    if (hits.size() < 2) return 0;
    
    int max_val = *max_element(hits.begin(), hits.end());
    int second_max = 0;
    for (int h : hits) {
        if (h > second_max && h < max_val) {
            second_max = h;
        }
    }
    return second_max;
}

bool ltage::is_entry_weak(int component, int index) {
    return (tagged_tables[component - 1][index].ctr >= -1 &&
            tagged_tables[component - 1][index].ctr <= 1);
}

void ltage::allocate_entry(int component, int index, uint64_t tag) {
    if (component > 0 && component - 1 < (int)tagged_tables.size()) {
        if (index < (int)tagged_tables[component - 1].size()) {
            tagged_tables[component - 1][index].ctr = -1;  // Weak not-taken
            tagged_tables[component - 1][index].tag = static_cast<uint16_t>(tag);
            tagged_tables[component - 1][index].u = 0;
            allocations++;
        }
    }
}

uint8_t ltage::get_pseudo_random() {
    // Simple 2-bit counter for allocation priority
    uint8_t old = pseudo_random_counter;
    pseudo_random_counter = (pseudo_random_counter + 1) & 0x3;
    return old;
}

void ltage::periodic_reset() {
    // Alternate reset of useful counter bits (as per paper)
    if (reset_msb_phase) {
        for (auto& table : tagged_tables) {
            for (auto& entry : table) {
                entry.u &= 0x1;  // Clear MSB
            }
        }
    } else {
        for (auto& table : tagged_tables) {
            for (auto& entry : table) {
                entry.u &= 0x2;  // Clear LSB
            }
        }
    }
    reset_msb_phase = !reset_msb_phase;
}

// === LOOP PREDICTOR FUNCTIONS ===

bool ltage::is_loop_branch(uint64_t pc) {
    auto it = pc_to_loop_entry.find(pc);
    if (it == pc_to_loop_entry.end()) return false;
    
    int entry_idx = it->second;
    int set = entry_idx / cfg.loop_associativity;
    int way = entry_idx % cfg.loop_associativity;
    
    return loop_table[set][way].valid && 
           loop_table[set][way].confidence >= cfg.loop_confidence_threshold;
}

bool ltage::predict_loop(uint64_t pc) {
    auto it = pc_to_loop_entry.find(pc);
    if (it == pc_to_loop_entry.end()) return false;
    
    int entry_idx = it->second;
    int set = entry_idx / cfg.loop_associativity;
    int way = entry_idx % cfg.loop_associativity;
    
    LoopEntry& entry = loop_table[set][way];
    
    // If loop confidence is high, predict based on iteration count
    if (entry.confidence >= cfg.loop_confidence_threshold && entry.past_iteration_count > 0) {
        // Predict exit when current iteration reaches past_iteration_count
        return (entry.current_iteration_count >= entry.past_iteration_count);
    }
    return false;
}

void ltage::update_loop(uint64_t pc, bool taken) {
    auto it = pc_to_loop_entry.find(pc);
    if (it == pc_to_loop_entry.end()) return;
    
    int entry_idx = it->second;
    int set = entry_idx / cfg.loop_associativity;
    int way = entry_idx % cfg.loop_associativity;
    
    LoopEntry& entry = loop_table[set][way];
    
    if (taken) {
        // Branch taken: increment current iteration
        entry.current_iteration_count++;
    } else {
        // Branch not taken: possible loop exit
        if (entry.current_iteration_count > 0) {
            // Check if this is a regular loop
            if (entry.past_iteration_count == 0) {
                // First exit detected
                entry.past_iteration_count = entry.current_iteration_count;
                entry.confidence = 1;
            } else if (entry.past_iteration_count == entry.current_iteration_count) {
                // Same iteration count as before
                entry.confidence = static_cast<int8_t>(std::min(3, entry.confidence + 1));
            } else {
                // Different iteration count - not a regular loop
                entry.confidence = static_cast<int8_t>(std::max(0, entry.confidence - 1));
                if (entry.confidence == 0) {
                    entry.past_iteration_count = 0;
                }
            }
        }
        entry.current_iteration_count = 0;
    }
}

int ltage::find_loop_entry(uint64_t pc) {
    // Check if PC already has an entry
    auto it = pc_to_loop_entry.find(pc);
    if (it != pc_to_loop_entry.end()) {
        return it->second;
    }
    
    // Find a free entry using age-based replacement
    int best_set = -1;
    int best_way = -1;
    uint8_t max_age = 0;
    
    for (int set = 0; set < (int)loop_table.size(); set++) {
        for (int way = 0; way < cfg.loop_associativity; way++) {
            if (!loop_table[set][way].valid) {
                // Found free entry
                allocate_loop_entry(pc, 0);
                return set * cfg.loop_associativity + way;
            }
            // Track entry with largest age for replacement
            if (loop_table[set][way].age > max_age) {
                max_age = loop_table[set][way].age;
                best_set = set;
                best_way = way;
            }
        }
    }
    
    // Replace oldest entry if no free entry found
    if (best_set >= 0 && best_way >= 0) {
        loop_table[best_set][best_way].valid = false;
        allocate_loop_entry(pc, 0);
        return best_set * cfg.loop_associativity + best_way;
    }
    
    return -1;
}

void ltage::allocate_loop_entry(uint64_t pc, uint32_t iteration_count) {
    int entry_idx = find_loop_entry(pc);
    if (entry_idx < 0) return;
    
    int set = entry_idx / cfg.loop_associativity;
    int way = entry_idx % cfg.loop_associativity;
    
    LoopEntry& entry = loop_table[set][way];
    entry.pc = pc;
    entry.past_iteration_count = 0;
    entry.current_iteration_count = iteration_count;
    entry.confidence = 0;
    entry.age = 255;  // Maximum age
    entry.valid = true;
    entry.partial_tag = static_cast<uint16_t>(pc & 0x3FFF);  // 14-bit tag
    
    pc_to_loop_entry[pc] = entry_idx;
}

void ltage::update_loop_age(int entry_idx, bool used, bool valid) {
    int set = entry_idx / cfg.loop_associativity;
    int way = entry_idx % cfg.loop_associativity;
    
    LoopEntry& entry = loop_table[set][way];
    if (!entry.valid) return;
    
    if (used && valid) {
        // Entry was used and provided valid prediction
        entry.age = static_cast<uint8_t>(std::min(255, entry.age + 1));
    } else {
        // Entry was a possible replacement target or not valid
        if (entry.age > 0) entry.age--;
    }
}

bool ltage::is_loop_confidence_high(int entry_idx) {
    int set = entry_idx / cfg.loop_associativity;
    int way = entry_idx % cfg.loop_associativity;
    
    return loop_table[set][way].valid &&
           loop_table[set][way].confidence >= cfg.loop_confidence_threshold;
}

void ltage::detect_loop(uint64_t pc, bool taken) {
    // Called on every branch to detect loop patterns
    // Similar to update_loop but for detection
    auto it = pc_to_loop_entry.find(pc);
    if (it != pc_to_loop_entry.end()) {
        int entry_idx = it->second;
        int set = entry_idx / cfg.loop_associativity;
        int way = entry_idx % cfg.loop_associativity;
        
        LoopEntry& entry = loop_table[set][way];
        
        // Increment current iteration on taken branches
        if (taken) {
            entry.current_iteration_count++;
        }
    }
}

// === MAIN PREDICTION FUNCTION ===

bool ltage::predict_branch(champsim::address ip) {
    predictions++;
    
    uint64_t pc = ip.to<uint64_t>();
    
    // Determine if in kernel mode
    bool kernel = is_kernel_address(pc);
    in_kernel_mode = kernel;
    
    // Get appropriate history
    uint64_t history = get_history_bits(cfg.max_history, kernel);
    uint64_t path = kernel ? kernel_path_history : user_path_history;
    
    // 1. Try Loop Predictor
    bool loop_pred = false;
    bool use_loop = false;
    int loop_entry = -1;
    
    if (is_loop_branch(pc)) {
        loop_pred = predict_loop(pc);
        use_loop = true;
        loop_predictions++;
        
        // Find loop entry index for update
        auto it = pc_to_loop_entry.find(pc);
        if (it != pc_to_loop_entry.end()) {
            loop_entry = it->second;
        }
    }
    
    // 2. TAGE Prediction
    uint64_t base_idx = pc % bimodal_table.size();
    bool base_pred = bimodal_table[base_idx].ctr >= 2;
    
    std::vector<int> hitting_components;
    std::vector<int> hit_entry_indices;
    find_hits(pc, history, path, hitting_components, hit_entry_indices);
    
    bool tage_final_pred = base_pred;
    int provider_component = 0;
    int provider_entry = -1;
    
    if (!hitting_components.empty()) {
        tag_hits++;
        provider_component = *max_element(hitting_components.begin(), 
                                         hitting_components.end());
        for (size_t k = 0; k < hitting_components.size(); k++) {
            if (hitting_components[k] == provider_component) {
                provider_entry = hit_entry_indices[k];
                break;
            }
        }
        
        if (provider_entry >= 0) {
            // Check if entry is weak and use_alt_on_na is negative
            bool weak_entry = is_entry_weak(provider_component, provider_entry);
            bool use_alt = (weak_entry && use_alt_on_na_counter < 0);
            
            if (use_alt) {
                // Use alternate prediction
                int alt_idx = get_alternate_component(hitting_components);
                if (alt_idx > 0) {
                    int alt_entry = -1;
                    for (size_t k = 0; k < hitting_components.size(); k++) {
                        if (hitting_components[k] == alt_idx) {
                            alt_entry = hit_entry_indices[k];
                            break;
                        }
                    }
                    if (alt_entry >= 0) {
                        tage_final_pred = tagged_tables[alt_idx - 1][alt_entry].ctr >= 0;
                    }
                } else {
                    tage_final_pred = base_pred;
                }
            } else {
                tage_final_pred = tagged_tables[provider_component - 1][provider_entry].ctr >= 0;
            }
        }
    } else {
        base_used++;
    }
    
    // 3. Select final prediction
    // Loop predictor has priority if confidence is high
    bool final_pred;
    if (use_loop && is_loop_confidence_high(loop_entry)) {
        final_pred = loop_pred;
    } else {
        final_pred = tage_final_pred;
    }
    
    return final_pred;
}

// === UPDATE FUNCTION ===

void ltage::last_branch_result(champsim::address ip, champsim::address branch_target, 
                               bool taken, uint8_t branch_type) {
    uint64_t pc = ip.to<uint64_t>();
    bool kernel = is_kernel_address(pc);
    
    // Get appropriate history
    uint64_t history = get_history_bits(cfg.max_history, kernel);
    uint64_t path = kernel ? kernel_path_history : user_path_history;
    
    // 1. Update Loop Predictor
    int loop_entry_idx = -1;
    auto it = pc_to_loop_entry.find(pc);
    if (it != pc_to_loop_entry.end()) {
        loop_entry_idx = it->second;
    }
    
    // Detect and update loop
    detect_loop(pc, taken);
    update_loop(pc, taken);
    
    // Update loop age
    if (loop_entry_idx >= 0) {
        bool used = (loop_entry_idx >= 0 && is_loop_branch(pc));
        update_loop_age(loop_entry_idx, used, true);
    }
    
    // 2. Update TAGE
    std::vector<int> hitting_components;
    std::vector<int> hit_entry_indices;
    find_hits(pc, history, path, hitting_components, hit_entry_indices);
    
    if (hitting_components.empty()) {
        // Update base predictor
        uint64_t base_idx = pc % bimodal_table.size();
        if (taken) {
            if (bimodal_table[base_idx].ctr < 3) bimodal_table[base_idx].ctr++;
        } else {
            if (bimodal_table[base_idx].ctr > 0) bimodal_table[base_idx].ctr--;
        }
    } else {
        // Find provider component
        int max_component = *max_element(hitting_components.begin(), 
                                        hitting_components.end());
        int provider_entry = -1;
        for (size_t k = 0; k < hitting_components.size(); k++) {
            if (hitting_components[k] == max_component) {
                provider_entry = hit_entry_indices[k];
                break;
            }
        }
        
        if (provider_entry >= 0) {
            // Update provider counter
            if (taken) {
                if (tagged_tables[max_component - 1][provider_entry].ctr < 3)
                    tagged_tables[max_component - 1][provider_entry].ctr++;
            } else {
                if (tagged_tables[max_component - 1][provider_entry].ctr > -4)
                    tagged_tables[max_component - 1][provider_entry].ctr--;
            }
            
            // Update alternate prediction if useful counter is null
            if (tagged_tables[max_component - 1][provider_entry].u == 0) {
                int alt_idx = get_alternate_component(hitting_components);
                if (alt_idx > 0) {
                    int alt_entry = -1;
                    for (size_t k = 0; k < hitting_components.size(); k++) {
                        if (hitting_components[k] == alt_idx) {
                            alt_entry = hit_entry_indices[k];
                            break;
                        }
                    }
                    if (alt_entry >= 0) {
                        if (taken) {
                            if (tagged_tables[alt_idx - 1][alt_entry].ctr < 3)
                                tagged_tables[alt_idx - 1][alt_entry].ctr++;
                        } else {
                            if (tagged_tables[alt_idx - 1][alt_entry].ctr > -4)
                                tagged_tables[alt_idx - 1][alt_entry].ctr--;
                        }
                    }
                }
            }
            
            // Compute alternate prediction for useful counter update
            int alt_idx = get_alternate_component(hitting_components);
            bool alt_pred;
            if (alt_idx > 0) {
                int alt_entry = -1;
                for (size_t k = 0; k < hitting_components.size(); k++) {
                    if (hitting_components[k] == alt_idx) {
                        alt_entry = hit_entry_indices[k];
                        break;
                    }
                }
                if (alt_entry >= 0) {
                    alt_pred = tagged_tables[alt_idx - 1][alt_entry].ctr >= 0;
                } else {
                    alt_pred = false;
                }
            } else {
                uint64_t base_idx = pc % bimodal_table.size();
                alt_pred = bimodal_table[base_idx].ctr >= 2;
            }
            
            bool final_pred = tagged_tables[max_component - 1][provider_entry].ctr >= 0;
            bool alt_diff = (alt_pred != final_pred);
            
            // Update useful counter
            if (alt_diff) {
                if (taken == final_pred) {
                    if (tagged_tables[max_component - 1][provider_entry].u < 3)
                        tagged_tables[max_component - 1][provider_entry].u++;
                } else {
                    if (tagged_tables[max_component - 1][provider_entry].u > 0)
                        tagged_tables[max_component - 1][provider_entry].u--;
                }
            }
            
            // Allocate on misprediction
            if (taken != final_pred && max_component < cfg.num_components - 1) {
                bool allocated = false;
                
                // Use probabilistic allocation (as per paper)
                uint8_t rand = get_pseudo_random();
                int start_component = max_component + 1;
                int end_component = cfg.num_components - 1;
                
                // Priority: 1/2 for i+1, 1/4 for i+2, 1/4 for i+3
                int search_components[3] = {0, 0, 0};
                if (rand < 2) {
                    search_components[0] = start_component;
                } else if (rand == 2) {
                    search_components[0] = start_component + 1;
                } else {
                    search_components[0] = start_component + 2;
                }
                
                for (int ci = 0; ci < 1 && !allocated; ci++) {
                    int comp = search_components[ci];
                    if (comp <= end_component) {
                        uint64_t idx = compute_index(pc, history, path, comp);
                        if (idx < tagged_tables[comp - 1].size()) {
                            if (tagged_tables[comp - 1][idx].u == 0) {
                                uint64_t tag = compute_tag(pc, history, path, comp);
                                allocate_entry(comp, static_cast<int>(idx), tag);
                                allocated = true;
                            }
                        }
                    }
                }
                
                // If no allocation, decrement useful counters
                if (!allocated) {
                    for (int i = max_component + 1; i < cfg.num_components; i++) {
                        uint64_t idx = compute_index(pc, history, path, i);
                        if (idx < tagged_tables[i - 1].size()) {
                            if (tagged_tables[i - 1][idx].u > 0)
                                tagged_tables[i - 1][idx].u--;
                        }
                    }
                }
            }
        }
    }
    
    // 3. Update USE_ALT_ON_NA counter
    // This tracks whether using alternate prediction for new entries helps
    // In a full implementation, this would be updated based on prediction accuracy
    // For now, we keep it as a simple counter
    
    // 4. Update histories
    if (kernel) {
        kernel_global_history <<= 1;
        kernel_global_history[0] = taken;
        kernel_path_history = (kernel_path_history << 1) | (taken ? 1ULL : 0ULL);
        kernel_path_history &= (1ULL << cfg.path_history_bits) - 1;
    } else {
        user_global_history <<= 1;
        user_global_history[0] = taken;
        user_path_history = (user_path_history << 1) | (taken ? 1ULL : 0ULL);
        user_path_history &= (1ULL << cfg.path_history_bits) - 1;
    }
    
    // 5. Periodic reset (every 512K branches as per paper)
    reset_counter++;
    if (reset_counter >= 524288) {  // 512K
        periodic_reset();
        reset_counter = 0;
    }
}

void ltage::print_config() {
    std::cout << "\n=== L-TAGE Predictor Configuration ===" << std::endl;
    std::cout << "Number of TAGE components: " << cfg.num_components << std::endl;
    std::cout << "Base table size: " << cfg.base_table_size << std::endl;
    std::cout << "Alpha: " << cfg.alpha << std::endl;
    std::cout << "L1: " << cfg.L1 << std::endl;
    std::cout << "Max history: " << cfg.max_history << std::endl;
    std::cout << "\nHistory lengths: ";
    for (int i = 1; i < cfg.num_components; i++) {
        std::cout << history_lengths[i];
        if (i < cfg.num_components - 1) std::cout << ", ";
    }
    std::cout << std::endl;
    std::cout << "\nTag widths: ";
    for (int i = 0; i < cfg.num_components - 1; i++) {
        std::cout << tag_widths[i];
        if (i < cfg.num_components - 2) std::cout << ", ";
    }
    std::cout << std::endl;
    std::cout << "\nLoop predictor: " << cfg.loop_table_size 
              << " entries, " << cfg.loop_associativity << "-way" << std::endl;
    std::cout << "=====================================" << std::endl;
}

void ltage::print_stats() {
    std::cout << "\n=== L-TAGE Predictor Statistics ===" << std::endl;
    std::cout << "Total predictions: " << predictions << std::endl;
    if (predictions > 0) {
        std::cout << "Tag hits: " << tag_hits << " (" 
                  << std::fixed << std::setprecision(1)
                  << (static_cast<double>(tag_hits) * 100.0 / static_cast<double>(predictions)) << "%)" << std::endl;
        std::cout << "Base used: " << base_used << " (" 
                  << std::fixed << std::setprecision(1)
                  << (static_cast<double>(base_used) * 100.0 / static_cast<double>(predictions)) << "%)" << std::endl;
        std::cout << "Loop predictions: " << loop_predictions << " (" 
                  << std::fixed << std::setprecision(1)
                  << (static_cast<double>(loop_predictions) * 100.0 / static_cast<double>(predictions)) << "%)" << std::endl;
    }
    std::cout << "Allocations: " << allocations << std::endl;
    std::cout << "USE_ALT_ON_NA: " << (int)use_alt_on_na_counter << std::endl;
    std::cout << "====================================" << std::endl;
}
