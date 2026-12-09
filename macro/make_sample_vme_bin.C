// Generate a synthetic 2024 RIBLL1 VME binary file for end-to-end unpacker verification
#include <fstream>
#include <vector>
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
  std::snprintf(fhdr, sizeof(fhdr), "CSHINE 2024 RIBLL1 VME Synthetic Test Stream\n");
  fout.write(fhdr, 1024);

  auto writeWord = [&](uint32_t w) { fout.write(reinterpret_cast<const char*>(&w), 4); };

  writeWord(0xFFFFFFFFu);

  for (int ev = 0; ev < nEvents; ++ev) {
    writeWord(static_cast<uint32_t>(ev + 1));

    // Crate 1: V775N (Geo 3), V775 (Geo 5), V785 (Geo 17, 18)
    writeWord(0xFFFF0000u);
    writeWord(1u);
    for (int k = 0; k < 6; ++k) writeWord(0u);

    writeWord(MakeCaenHeader(3, 1, 1));
    writeWord(MakeCaenData16(3, 0, 220 + ev));
    writeWord(MakeCaenEOB(3, ev + 1));

    writeWord(MakeCaenHeader(5, 1, 2));
    writeWord(MakeCaenData32(5, 0, 350 + ev));
    writeWord(MakeCaenData32(5, 1, 410 + ev));
    writeWord(MakeCaenEOB(5, ev + 1));

    writeWord(MakeCaenHeader(17, 1, 2));
    writeWord(MakeCaenData32(17, 0, 850 + ev * 5));
    writeWord(MakeCaenData32(17, 1, 920 + ev * 5));
    writeWord(MakeCaenEOB(17, ev + 1));

    writeWord(MakeCaenHeader(18, 1, 1));
    writeWord(MakeCaenData32(18, 0, 1280 + ev * 10));
    writeWord(MakeCaenEOB(18, ev + 1));

    // Crate 2: SSD V785 ADCs (Geo 3=L1, 4=L2F, 5=L2B, 6=CsI)
    writeWord(0xFFFF0000u);
    writeWord(2u);
    for (int k = 0; k < 6; ++k) writeWord(0u);

    for (uint32_t g = 3; g <= 6; ++g) {
      writeWord(MakeCaenHeader(g, 2, 1));
      writeWord(MakeCaenData32(g, 0, 500 + g * 100 + ev * 3));
      writeWord(MakeCaenEOB(g, ev + 1));
    }

    writeWord(0xFFFFFFFFu);
  }
  fout.close();
  std::cout << "[OK] Generated synthetic 2024 VME binary file: " << outFile
            << " (" << nEvents << " events)" << std::endl;
}
