// Generate a synthetic 2024 RIBLL1 VME binary file matching real 2024 crate/geo slots
#include <fstream>
#include <cstdint>
#include <cstring>
#include <iostream>

static inline uint32_t MakeCaenHeader(uint32_t geo, uint32_t crate, uint32_t cnt) {
  return ((geo & 0x1Fu) << 27) | (0x2u << 24) | ((crate & 0xFFu) << 16) | ((cnt & 0x3Fu) << 8);
}
static inline uint32_t MakeCaenData32(uint32_t geo, uint32_t ch, uint32_t val) {
  return ((geo & 0x1Fu) << 27) | (0x0u << 24) | ((ch & 0x1Fu) << 16) | (val & 0xFFFu);
}
static inline uint32_t MakeCaenData16(uint32_t geo, uint32_t ch, uint32_t val) {
  return ((geo & 0x1Fu) << 27) | (0x0u << 24) | ((ch & 0xFu) << 17) | (val & 0xFFFu);
}
static inline uint32_t MakeCaenEOB(uint32_t geo, uint32_t evtCnt) {
  return ((geo & 0x1Fu) << 27) | (0x4u << 24) | (evtCnt & 0xFFFFFFu);
}

void make_sample_vme_bin(const char* outFile = "build/sample_2024.vme", int nEvents = 20) {
  std::ofstream fout(outFile, std::ios::binary);
  char fhdr[1024];
  std::memset(fhdr, 0, sizeof(fhdr));
  std::snprintf(fhdr, sizeof(fhdr), "CSHINE 2024 RIBLL1 VME Real-Slot Synthetic Test Stream\n");
  fout.write(fhdr, 1024);

  auto writeWord = [&](uint32_t w) { fout.write(reinterpret_cast<const char*>(&w), 4); };
  writeWord(0xFFFFFFFFu);

  for (int ev = 0; ev < nEvents; ++ev) {
    writeWord(static_cast<uint32_t>(ev + 1));

    // Crate 1: Geo 4 (V775N Neutron TDC), Geo 20 (V785 Neutron ADC), Geo 13 (V775 Gamma TDC), Geo 17 (V785 Gamma ADC)
    writeWord(0xFFFF0000u);
    writeWord(1u);
    for (int k = 0; k < 6; ++k) writeWord(0u);

    writeWord(MakeCaenHeader(4, 1, 2));
    writeWord(MakeCaenData16(4, 0, 350 + ev) | (1u << 14));
    writeWord(MakeCaenData16(4, 1, 410 + ev) | (1u << 14));
    writeWord(MakeCaenEOB(4, ev + 1));

    writeWord(MakeCaenHeader(20, 1, 2));
    writeWord(MakeCaenData32(20, 0, 850 + ev * 5));
    writeWord(MakeCaenData32(20, 1, 920 + ev * 5));
    writeWord(MakeCaenEOB(20, ev + 1));

    writeWord(MakeCaenHeader(13, 1, 1));
    writeWord(MakeCaenData32(13, 0, 220 + ev) | (1u << 14));
    writeWord(MakeCaenEOB(13, ev + 1));

    writeWord(MakeCaenHeader(17, 1, 1));
    writeWord(MakeCaenData32(17, 0, 1280 + ev * 10));
    writeWord(MakeCaenEOB(17, ev + 1));

    // Crate 2: SSD0 L1+CsI (Geo 3 ch 0 & 16), SSD0 L2F+L2B (Geo 10 ch 0 & 16)
    writeWord(0xFFFF0000u);
    writeWord(2u);
    for (int k = 0; k < 6; ++k) writeWord(0u);

    writeWord(MakeCaenHeader(3, 2, 2));
    writeWord(MakeCaenData32(3, 0, 620 + ev * 3));
    writeWord(MakeCaenData32(3, 16, 1100 + ev * 5));
    writeWord(MakeCaenEOB(3, ev + 1));

    writeWord(MakeCaenHeader(10, 2, 2));
    writeWord(MakeCaenData32(10, 0, 740 + ev * 3));
    writeWord(MakeCaenData32(10, 16, 735 + ev * 3));
    writeWord(MakeCaenEOB(10, ev + 1));

    writeWord(0xFFFFFFFFu);
  }
  fout.close();
  std::cout << "[OK] Generated real-slot 2024 VME binary file: " << outFile << std::endl;
}
