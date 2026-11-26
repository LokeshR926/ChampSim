#include "tage_sc.h"

#include <algorithm>
#include <cstdlib>
#include <iomanip>
#include <iostream>

int8_t tage_sc::sat_update(int8_t val, bool inc, int8_t min_v, int8_t max_v) {
  if (inc)
    return (val < max_v) ? static_cast<int8_t>(val + 1) : max_v;
  return (val > min_v) ? static_cast<int8_t>(val - 1) : min_v;
}

void tage_sc::initialize_predictor() {
  int num_tagged = cfg.num_components - 1;
  history_lengths.resize(cfg.num_components);
  history_lengths[0] = 0;

  for (int i = 1; i < cfg.num_components; i++) {
    history_lengths[i] = static_cast<int>(std::pow(cfg.alpha, i - 1) * cfg.L1 + 0.5);
    history_lengths[i] = std::clamp(history_lengths[i], 2, cfg.max_history);
  }

  int idx_bits = static_cast<int>(std::log2(cfg.entries_per_table));
  bimodal_table.assign(cfg.base_table_size, BimodalEntry{});
  tagged_tables.resize(num_tagged);
  idx_fh.resize(num_tagged);
  tag_fh0.resize(num_tagged);
  tag_fh1.resize(num_tagged);

  for (int i = 0; i < num_tagged; i++) {
    tagged_tables[i].assign(cfg.entries_per_table, TaggedEntry{});
    idx_fh[i].init(history_lengths[i + 1], idx_bits);
    tag_fh0[i].init(history_lengths[i + 1], cfg.tag_width);
    tag_fh1[i].init(history_lengths[i + 1], cfg.tag_width - 1);
  }

  // Initialize Statistical Corrector tables
  int sc_size = 1 << cfg.sc_table_bits;
  sc_bias.assign(sc_size, 0);
  for (int g = 0; g < SC_NUM_GEHL; g++) {
    sc_gehl[g].assign(sc_size, 0);
  }
  sc_local.assign(sc_size, 0);
  local_hist_table.assign(cfg.sc_lht_size, 0);

  global_history.reset();
  path_history = 0;
  use_alt_on_na = 0;
  reset_counter = 0;
  reset_msb_phase = true;

  print_config();
}

uint64_t tage_sc::lfsr() {
  uint64_t bit = ((lfsr_state >> 0) ^ (lfsr_state >> 1) ^ (lfsr_state >> 3) ^ (lfsr_state >> 4)) & 1ULL;
  lfsr_state = (lfsr_state >> 1) | (bit << 63);
  return lfsr_state;
}

uint32_t tage_sc::compute_index(uint64_t pc, int component) const {
  if (component == 0) {
    return static_cast<uint32_t>((pc >> 2) & (cfg.base_table_size - 1));
  }
  int bank = component - 1;
  uint32_t mask = static_cast<uint32_t>(cfg.entries_per_table - 1);
  uint32_t p = static_cast<uint32_t>(pc >> 2);
  uint32_t idx = p ^ (p >> (9 - (bank % 8))) ^ idx_fh[bank].comp ^ (path_history & mask);
  return idx & mask;
}

uint16_t tage_sc::compute_tag(uint64_t pc, int component) const {
  int bank = component - 1;
  uint32_t p = static_cast<uint32_t>(pc >> 2);
  uint32_t tag = p ^ tag_fh0[bank].comp ^ (tag_fh1[bank].comp << 1);
  return static_cast<uint16_t>(tag & ((1u << cfg.tag_width) - 1u));
}

uint32_t tage_sc::get_sc_bias_idx(uint64_t pc, bool t_pred, bool high_conf) const {
  uint32_t mask = (1u << cfg.sc_table_bits) - 1u;
  uint32_t p = static_cast<uint32_t>(pc >> 2);
  return ((p << 2) ^ (t_pred ? 1u : 0u) ^ (high_conf ? 2u : 0u)) & mask;
}

uint32_t tage_sc::get_sc_gehl_idx(uint64_t pc, int g) const {
  uint32_t mask = (1u << cfg.sc_table_bits) - 1u;
  uint32_t p = static_cast<uint32_t>(pc >> 2);
  uint32_t h = 0;
  for (int i = 0; i < SC_HIST_LEN[g]; i++) {
    if (global_history[i])
      h ^= (1u << (i % cfg.sc_table_bits));
  }
  return (p ^ (p >> cfg.sc_table_bits) ^ h) & mask;
}

uint32_t tage_sc::get_sc_local_idx(uint64_t pc) const {
  uint32_t mask = (1u << cfg.sc_table_bits) - 1u;
  uint32_t p = static_cast<uint32_t>(pc >> 2);
  uint32_t lh = local_hist_table[p & (cfg.sc_lht_size - 1)];
  return (p ^ lh) & mask;
}

void tage_sc::periodic_reset() {
  uint8_t mask = reset_msb_phase ? 0x1 : 0x2;
  for (auto& table : tagged_tables) {
    for (auto& entry : table) {
      entry.u &= mask;
    }
  }
  reset_msb_phase = !reset_msb_phase;
}

bool tage_sc::predict_branch(champsim::address ip) {
 // predictions++;
  uint64_t pc = ip.to<uint64_t>();

  last_predicted_ip = pc;
  // 1. Base bimodal prediction
  uint32_t base_idx = compute_index(pc, 0);
  bool base_pred = (bimodal_table[base_idx].ctr >= 2);

  // 2. Tagged table lookup (longest matching history wins)
  provider_comp = 0;
  alt_comp = 0;
  provider_idx = base_idx;
  alt_idx = base_idx;

  for (int comp = cfg.num_components - 1; comp >= 1; comp--) {
    uint32_t idx = compute_index(pc, comp);
    uint16_t tag = compute_tag(pc, comp);
    const auto& entry = tagged_tables[comp - 1][idx];
    if (entry.valid && entry.tag == tag) {
      if (provider_comp == 0) {
        provider_comp = comp;
        provider_idx = idx;
      } else {
        alt_comp = comp;
        alt_idx = idx;
        break;
      }
    }
  }

  if (provider_comp == 0) {
    //base_used++;
    provider_pred = base_pred;
    alt_pred = base_pred;
    tage_pred = base_pred;
    tage_high_conf = (bimodal_table[base_idx].ctr == 0 || bimodal_table[base_idx].ctr == 3);
  } else {
    //tag_hits++;
    const auto& p_ent = tagged_tables[provider_comp - 1][provider_idx];
    provider_pred = (p_ent.ctr >= 0);
    alt_pred = (alt_comp == 0) ? base_pred : (tagged_tables[alt_comp - 1][alt_idx].ctr >= 0);

    bool newly_allocated = (p_ent.ctr == 0 || p_ent.ctr == -1);
    tage_pred = (newly_allocated && use_alt_on_na >= 0) ? alt_pred : provider_pred;
    tage_high_conf = (p_ent.ctr == 3 || p_ent.ctr == -4);
  }

  // 3. Statistical Corrector (SC) sum
  sc_lsum = 0;
  sc_lsum += 2 * sc_bias[get_sc_bias_idx(pc, tage_pred, tage_high_conf)] + 1;
  for (int g = 0; g < SC_NUM_GEHL; g++) {
    sc_lsum += 2 * sc_gehl[g][get_sc_gehl_idx(pc, g)] + 1;
  }
  sc_lsum += 2 * sc_local[get_sc_local_idx(pc)] + 1;

  int override_thresh = tage_high_conf ? (sc_update_thresh * 2) : (sc_update_thresh / 2);
  bool sc_pred = (sc_lsum >= 0);

  if (std::abs(sc_lsum) > override_thresh && sc_pred != tage_pred) {
    final_pred = sc_pred;
    sc_overrode = true;
    //sc_overrides++;
  } else {
    final_pred = tage_pred;
    sc_overrode = false;
  }

  return final_pred;
}

void tage_sc::last_branch_result(champsim::address ip, champsim::address branch_target, bool taken, uint8_t branch_type) {
  if (branch_type != BRANCH_CONDITIONAL) {
    return;
  }

  uint64_t pc = ip.to<uint64_t>();
  if (pc != last_predicted_ip) {
    state_mismatches++;
    predict_branch(ip);
  }

  predictions++;
  if (provider_comp == 0)
    base_used++;
  else
    tag_hits++;
  if (sc_overrode)
    sc_overrides++;

  uint32_t base_idx = compute_index(pc, 0);

  // Track SC override effectiveness
  if (sc_overrode) {
    if (final_pred == taken)
      sc_correct_overrides++;
    else
      sc_wrong_overrides++;
  }

  // 1. Train Statistical Corrector on misprediction or low margin
  bool sc_pred = (sc_lsum >= 0);
  if (sc_pred != taken || std::abs(sc_lsum) < sc_update_thresh) {
    uint32_t b_idx = get_sc_bias_idx(pc, tage_pred, tage_high_conf);
    sc_bias[b_idx] = sat_update(sc_bias[b_idx], taken, -32, 31);

    for (int g = 0; g < SC_NUM_GEHL; g++) {
      uint32_t g_idx = get_sc_gehl_idx(pc, g);
      sc_gehl[g][g_idx] = sat_update(sc_gehl[g][g_idx], taken, -32, 31);
    }

    uint32_t l_idx = get_sc_local_idx(pc);
    sc_local[l_idx] = sat_update(sc_local[l_idx], taken, -32, 31);

    if (sc_pred != taken)
      sc_update_thresh = std::min(64, sc_update_thresh + 1);
    else
      sc_update_thresh = std::max(10, sc_update_thresh - 1);
  }

  // 2. Update TAGE usefulness, use_alt_on_na, and provider counter
  if (provider_comp > 0) {
    auto& p_ent = tagged_tables[provider_comp - 1][provider_idx];
    bool newly_allocated = (p_ent.ctr == 0 || p_ent.ctr == -1);

    if (newly_allocated && provider_pred != alt_pred) {
      use_alt_on_na = sat_update(use_alt_on_na, (alt_pred == taken), -8, 7);
    }

    if (provider_pred != alt_pred) {
      if (provider_pred == taken && p_ent.u < 3)
        p_ent.u++;
      else if (provider_pred != taken && p_ent.u > 0)
        p_ent.u--;
    }

    p_ent.ctr = sat_update(p_ent.ctr, taken, -4, 3);
  } else {
    if (taken && bimodal_table[base_idx].ctr < 3)
      bimodal_table[base_idx].ctr++;
    else if (!taken && bimodal_table[base_idx].ctr > 0)
      bimodal_table[base_idx].ctr--;
  }

  // 3. Allocate in a longer-history table on TAGE misprediction (including base!)
  if (tage_pred != taken && provider_comp < cfg.num_components - 1) {
    bool allocated = false;
    for (int comp = provider_comp + 1; comp < cfg.num_components; comp++) {
      uint32_t idx = compute_index(pc, comp);
      auto& cand = tagged_tables[comp - 1][idx];
      if (!cand.valid || cand.u == 0) {
        if (comp < cfg.num_components - 1 && (lfsr() % 3 == 0))
          continue; // Favor shorter histories without starving longer ones
        cand.valid = true;
        cand.tag = compute_tag(pc, comp);
        cand.ctr = taken ? 0 : -1;
        cand.u = 0;
        allocations++;
        allocated = true;
        break;
      }
    }

    if (!allocated) {
      for (int comp = provider_comp + 1; comp < cfg.num_components; comp++) {
        uint32_t idx = compute_index(pc, comp);
        if (tagged_tables[comp - 1][idx].u > 0)
          tagged_tables[comp - 1][idx].u--;
      }
    }
  }

  // 4. Periodic graceful reset of usefulness bits (every 256K branches)
  if (++reset_counter >= 262144) {
    periodic_reset();
    reset_counter = 0;
  }

  // 5. Update Global, Folded, Path, and Local Histories
  global_history <<= 1;
  global_history[0] = taken;
  for (int i = 0; i < cfg.num_components - 1; i++) {
    idx_fh[i].update(global_history);
    tag_fh0[i].update(global_history);
    tag_fh1[i].update(global_history);
  }

  path_history = ((path_history << 1) | static_cast<uint32_t>((pc >> 2) & 1ULL)) & 0xFFFFu;

  uint32_t lht_idx = static_cast<uint32_t>(pc >> 2) & (cfg.sc_lht_size - 1);
  local_hist_table[lht_idx] = ((local_hist_table[lht_idx] << 1) | (taken ? 1u : 0u)) & 0xFFFFu;
}

void tage_sc::print_config() const {
  std::cout << "\n=== TAGE-SC Predictor Configuration ===" << std::endl;
  std::cout << "Components: " << cfg.num_components << " (Base: " << cfg.base_table_size
            << ", Tagged: " << cfg.entries_per_table << " x " << (cfg.num_components - 1) << ")" << std::endl;
  std::cout << "History lengths: ";
  for (size_t i = 1; i < history_lengths.size(); i++) {
    std::cout << history_lengths[i] << (i + 1 < history_lengths.size() ? ", " : "\n");
  }
  std::cout << "SC Tables: Bias + " << SC_NUM_GEHL << " Global GEHL + 1 Local (" << (1 << cfg.sc_table_bits) << " entries each)" << std::endl;
  std::cout << "=======================================\n" << std::endl;
}

void tage_sc::print_stats() const {
  std::cout << "\n=== TAGE-SC Predictor Statistics ===" << std::endl;
  std::cout << "Total predictions: " << predictions << std::endl;
  if (predictions > 0) {
    std::cout << std::fixed << std::setprecision(2);
    std::cout << "Tag hits:  " << tag_hits << " (" << (100.0 * static_cast<double>(tag_hits) / static_cast<double>(predictions)) << "%)" << std::endl;
    std::cout << "Base used: " << base_used << " (" << (100.0 * static_cast<double>(base_used) / static_cast<double>(predictions)) << "%)" << std::endl;
  }
  std::cout << "Allocations: " << allocations << std::endl;
  std::cout << "SC overrides: " << sc_overrides << " (Correct: " << sc_correct_overrides
            << ", Wrong: " << sc_wrong_overrides << ")" << std::endl;
  std::cout << "State mismatches: " << state_mismatches << std::endl;
  std::cout << "====================================\n" << std::endl;
}
