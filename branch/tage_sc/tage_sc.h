#ifndef BRANCH_TAGE_SC_H
#define BRANCH_TAGE_SC_H

#include <array>
#include <bitset>
#include <cmath>
#include <cstdint>
#include <vector>

#include "instruction.h"
#include "modules.h"

class tage_sc : public champsim::modules::branch_predictor
{
private:
  static constexpr int MAX_GHR_LEN = 260;

  struct Config {
    int num_components = 8;      // 1 bimodal + 7 tagged tables
    int base_table_size = 8192;  // 2^13
    int entries_per_table = 512; // 2^9
    int tag_width = 11;
    double alpha = 2.0;
    int L1 = 5;
    int max_history = 256;

    // Statistical Corrector (SC) parameters
    int sc_table_bits = 9; // 512 entries per SC table
    int sc_lht_size = 256; // Local history table size
  } cfg;

  struct FoldedHistory {
    uint32_t comp = 0;
    int comp_len = 0;
    int orig_len = 0;
    int outpoint = 0;

    void init(int orig, int comp_bits) {
      comp = 0;
      orig_len = orig;
      comp_len = comp_bits;
      outpoint = orig_len % comp_len;
    }

    void update(const std::bitset<MAX_GHR_LEN>& ghr) {
      comp = (comp << 1) | (ghr[0] ? 1u : 0u);
      comp ^= (ghr[orig_len] ? (1u << outpoint) : 0u);
      comp ^= (comp >> comp_len);
      comp &= ((1u << comp_len) - 1u);
    }
  };

  struct TaggedEntry {
    int8_t ctr = 0;   // 3-bit signed: [-4, 3]
    uint16_t tag = 0; // Partial tag
    uint8_t u = 0;    // 2-bit useful counter: [0, 3]
    bool valid = false;
  };

  struct BimodalEntry {
    uint8_t ctr = 2; // 2-bit saturating: [0, 3]
  };

  // TAGE state
  std::vector<BimodalEntry> bimodal_table;
  std::vector<std::vector<TaggedEntry>> tagged_tables;
  std::vector<int> history_lengths;
  std::vector<FoldedHistory> idx_fh;
  std::vector<FoldedHistory> tag_fh0;
  std::vector<FoldedHistory> tag_fh1;

  std::bitset<MAX_GHR_LEN> global_history;
  uint32_t path_history = 0;
  int8_t use_alt_on_na = 0; // 4-bit signed: [-8, 7]
  uint64_t reset_counter = 0;
  bool reset_msb_phase = true;
  uint64_t lfsr_state = 0x123456789ABCDEF0ULL;

  // Statistical Corrector (SC) state: 6-bit signed counters [-32, 31]
  static constexpr int SC_NUM_GEHL = 4;
  static constexpr std::array<int, SC_NUM_GEHL> SC_HIST_LEN = {2, 4, 8, 16};
  std::vector<int8_t> sc_bias;
  std::array<std::vector<int8_t>, SC_NUM_GEHL> sc_gehl;
  std::vector<int8_t> sc_local;
  std::vector<uint32_t> local_hist_table;
  int sc_update_thresh = 35;

  // Cached prediction state for update
  int provider_comp = 0; // 0 = base, 1..num_components-1 = tagged
  int alt_comp = 0;
  uint32_t provider_idx = 0;
  uint32_t alt_idx = 0;
  bool provider_pred = false;
  bool alt_pred = false;
  bool tage_pred = false;
  bool tage_high_conf = false;
  int sc_lsum = 0;
  bool sc_overrode = false;
  bool final_pred = false;

  // Statistics
  uint64_t predictions = 0;
  uint64_t tag_hits = 0;
  uint64_t base_used = 0;
  uint64_t allocations = 0;
  uint64_t sc_overrides = 0;
  uint64_t sc_correct_overrides = 0;
  uint64_t sc_wrong_overrides = 0;
  uint64_t last_predicted_ip = 0;
  uint64_t state_mismatches = 0;

  // Helpers
  static int8_t sat_update(int8_t val, bool inc, int8_t min_v, int8_t max_v);
  uint64_t lfsr();
  uint32_t compute_index(uint64_t pc, int component) const;
  uint16_t compute_tag(uint64_t pc, int component) const;
  uint32_t get_sc_bias_idx(uint64_t pc, bool t_pred, bool high_conf) const;
  uint32_t get_sc_gehl_idx(uint64_t pc, int g) const;
  uint32_t get_sc_local_idx(uint64_t pc) const;
  void periodic_reset();
  void initialize_predictor();

public:
  tage_sc(O3_CPU* cpu) : champsim::modules::branch_predictor(cpu) {
    initialize_predictor();
  }

  ~tage_sc() {
    if (predictions > 0) print_stats();
  }

  bool predict_branch(champsim::address ip);
  void last_branch_result(champsim::address ip, champsim::address branch_target, bool taken, uint8_t branch_type);

  void print_config() const;
  void print_stats() const;
};

#endif
