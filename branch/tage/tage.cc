#include "tage.h"
#include <iostream>
#include <iomanip>

using namespace std;

void tage::initialize_predictor() {
    // Calculate history lengths (geometric series)
    history_lengths.resize(cfg.num_components);
    history_lengths[0] = 0;  // Base predictor
    
    for (int i = 1; i < cfg.num_components; i++) {
        history_lengths[i] = (int)(pow(cfg.alpha, i - 1) * cfg.L1 + 0.5);
        if (history_lengths[i] > cfg.max_history) {
            history_lengths[i] = cfg.max_history;
        }
        if (history_lengths[i] < 2) {
            history_lengths[i] = 2;
        }
    }

    // Allocate tables
    bimodal_table.resize(cfg.base_table_size);
    tagged_tables.resize(cfg.num_components - 1);
    for (int i = 0; i < cfg.num_components - 1; i++) {
        tagged_tables[i].resize(cfg.entries_per_table);
    }

    // Reset state
    global_history.reset();
    path_history = 0;
    reset_counter = 0;
    reset_msb_phase = true;
    predictions = 0;
    tag_hits = 0;
    base_used = 0;
    allocations = 0;

    print_config();
}

uint64_t tage::get_history_bits(int length) {
    uint64_t hist = 0;
    for (int i = 0; i < length && i < 64; i++) {
        if (global_history[i]) {
            hist |= (1ULL << i);
        }
    }
    return hist;
}

uint64_t tage::hash_combine(uint64_t pc, uint64_t history, int length) {
    uint64_t hash = pc;
    
    // XOR with history using different rotations
    for (int i = 0; i < length && i < 64; i++) {
        if (history & (1ULL << i)) {
            hash ^= (hash << (i % 16 + 1));
            hash ^= (hash >> (i % 13 + 1));
        }
    }
    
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

uint64_t tage::compute_index(uint64_t pc, uint64_t history, uint64_t path, int component) {
    if (component == 0) {
        // Base predictor: PC-indexed
        return pc % bimodal_table.size();
    }
    
    int hist_len = history_lengths[component];
    uint64_t table_size = tagged_tables[0].size();
    
    // Hash PC with history
    uint64_t hash = hash_combine(pc, history, hist_len);
    
    // Mix in path history
    hash ^= (path << 3) ^ (path >> 17);
    hash ^= (path << 7) ^ (path >> 13);
    
    // Fold to table size
    return hash & (table_size - 1);
}

uint64_t tage::compute_tag(uint64_t pc, uint64_t history, uint64_t path, int component) {
    int hist_len = history_lengths[component];
    
    uint64_t tag = hash_combine(pc, history, hist_len);
    tag ^= (path << 3) ^ (path >> 17);
    tag ^= (tag >> 19);
    tag ^= (tag << 13);
    tag ^= (tag >> 25);
    tag ^= (tag << 7);
    tag ^= (tag >> 11);
    
    return tag & ((1ULL << cfg.tag_width) - 1);
}

void tage::find_hits(uint64_t pc, std::vector<int>& hits, std::vector<int>& hit_indices) {
    hits.clear();
    hit_indices.clear();
    
    uint64_t history = get_history_bits(cfg.max_history);
    
    for (int i = 0; i < cfg.num_components - 1; i++) {
        uint64_t idx = compute_index(pc, history, path_history, i + 1);
        uint64_t tag = compute_tag(pc, history, path_history, i + 1);
        
        if (idx < tagged_tables[i].size()) {
            if (tagged_tables[i][idx].tag == static_cast<uint16_t>(tag)) {
                hits.push_back(i + 1);
                hit_indices.push_back(static_cast<int>(idx));
            }
        }
    }
}

int tage::get_alternate_component(const std::vector<int>& hits) {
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

void tage::allocate_entry(int component, int index, uint64_t tag) {
    if (component > 0 && component - 1 < (int)tagged_tables.size()) {
        if (index < (int)tagged_tables[component - 1].size()) {
            tagged_tables[component - 1][index].ctr = -1;  // Weak not-taken
            tagged_tables[component - 1][index].tag = static_cast<uint16_t>(tag);
            tagged_tables[component - 1][index].u = 0;
            allocations++;
        }
    }
}

uint64_t tage::lfsr() {
    uint64_t bit = ((lfsr_state >> 0) ^ (lfsr_state >> 1) ^ 
                    (lfsr_state >> 3) ^ (lfsr_state >> 4)) & 1;
    lfsr_state = (lfsr_state >> 1) | (bit << 63);
    return lfsr_state;
}

void tage::periodic_reset() {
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

bool tage::predict_branch(champsim::address ip) {
    predictions++;
    
    uint64_t pc = ip.to<uint64_t>();
    
    // Base predictor
    uint64_t base_idx = pc % bimodal_table.size();
    bool base_pred = bimodal_table[base_idx].ctr >= 2;
    
    // Find tagged hits
    std::vector<int> hitting_components;
    std::vector<int> hit_entry_indices;
    find_hits(pc, hitting_components, hit_entry_indices);
    
    bool final_pred = base_pred;
    
    if (!hitting_components.empty()) {
        tag_hits++;
        
        // Use component with longest history
        int max_component = *max_element(hitting_components.begin(), 
                                        hitting_components.end());
        int entry_idx = -1;
        for (size_t k = 0; k < hitting_components.size(); k++) {
            if (hitting_components[k] == max_component) {
                entry_idx = hit_entry_indices[k];
                break;
            }
        }
        
        if (entry_idx >= 0) {
            final_pred = tagged_tables[max_component - 1][entry_idx].ctr >= 0;
        }
    } else {
        base_used++;
    }
    
    return final_pred;
}

void tage::last_branch_result(champsim::address ip, champsim::address branch_target, 
                              bool taken, uint8_t branch_type) {
    uint64_t pc = ip.to<uint64_t>();
    uint64_t history = get_history_bits(cfg.max_history);
    
    // Find hits
    std::vector<int> hitting_components;
    std::vector<int> hit_entry_indices;
    find_hits(pc, hitting_components, hit_entry_indices);
    
    // If no hit, update base predictor
    if (hitting_components.empty()) {
        uint64_t base_idx = pc % bimodal_table.size();
        if (taken) {
            if (bimodal_table[base_idx].ctr < 3) bimodal_table[base_idx].ctr++;
        } else {
            if (bimodal_table[base_idx].ctr > 0) bimodal_table[base_idx].ctr--;
        }
    } else {
        // Find provider (longest history)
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
            
            // Update useful counter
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
            
            if (alt_diff) {
                if (taken == final_pred) {  // Correct
                    if (tagged_tables[max_component - 1][provider_entry].u < 3)
                        tagged_tables[max_component - 1][provider_entry].u++;
                } else {  // Incorrect
                    if (tagged_tables[max_component - 1][provider_entry].u > 0)
                        tagged_tables[max_component - 1][provider_entry].u--;
                }
            }
            
            // Allocate on misprediction
            if (taken != final_pred && max_component < cfg.num_components - 1) {
                bool allocated = false;
                for (int i = max_component + 1; i < cfg.num_components; i++) {
                    uint64_t idx = compute_index(pc, history, path_history, i);
                    if (idx < tagged_tables[i - 1].size()) {
                        if (tagged_tables[i - 1][idx].u == 0) {
                            if (lfsr() % 3 < 2) {  // Priority to shorter history
                                uint64_t tag = compute_tag(pc, history, path_history, i);
                                allocate_entry(i, static_cast<int>(idx), tag);
                                allocated = true;
                                break;
                            }
                        }
                    }
                }
                
                if (!allocated) {
                    for (int i = max_component + 1; i < cfg.num_components; i++) {
                        uint64_t idx = compute_index(pc, history, path_history, i);
                        if (idx < tagged_tables[i - 1].size()) {
                            if (tagged_tables[i - 1][idx].u > 0)
                                tagged_tables[i - 1][idx].u--;
                        }
                    }
                }
            }
        }
    }
    
    // Update global history (like gshare)
    global_history <<= 1;
    global_history[0] = taken;
    
    // Update path history
    path_history = (path_history << 1) | (taken ? 1ULL : 0ULL);
    if (cfg.max_history < 64) {
        path_history &= (1ULL << cfg.max_history) - 1;
    }
    
    // Periodic reset
    reset_counter++;
    if (reset_counter >= 262144) {
        periodic_reset();
        reset_counter = 0;
    }
}

void tage::print_config() {
    std::cout << "\n=== TAGE Predictor Configuration ===" << std::endl;
    std::cout << "Number of components: " << cfg.num_components << std::endl;
    std::cout << "Base table size: " << cfg.base_table_size << std::endl;
    std::cout << "Entries per tagged table: " << cfg.entries_per_table << std::endl;
    std::cout << "Tag width: " << cfg.tag_width << " bits" << std::endl;
    std::cout << "Alpha: " << cfg.alpha << std::endl;
    std::cout << "L1: " << cfg.L1 << std::endl;
    std::cout << "Max history: " << cfg.max_history << std::endl;
    std::cout << "History lengths: ";
    for (size_t i = 1; i < history_lengths.size(); i++) {
        std::cout << history_lengths[i];
        if (i < history_lengths.size() - 1) std::cout << ", ";
    }
    std::cout << std::endl;
    std::cout << "=====================================" << std::endl;
}

void tage::print_stats() {
    std::cout << "\n=== TAGE Predictor Statistics ===" << std::endl;
    std::cout << "Total predictions: " << predictions << std::endl;
    if (predictions > 0) {
        double tag_hit_rate = static_cast<double>(tag_hits * 100) / static_cast<double>(predictions);
        std::cout << "Tag hits: " << tag_hits << " (" 
                  << std::fixed << std::setprecision(1)
                  << tag_hit_rate << "%)" << std::endl;
        
        double base_used_rate = static_cast<double>(base_used * 100) / static_cast<double>(predictions);
        std::cout << "Base used: " << base_used << " (" 
                  << std::fixed << std::setprecision(1)
                  << base_used_rate << "%)" << std::endl;
    }
    std::cout << "Allocations: " << allocations << std::endl;
    std::cout << "====================================" << std::endl;
}
