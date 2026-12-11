#ifndef CSHINEDETECTORLIST_H
#define CSHINEDETECTORLIST_H 1

// Unique identifier for all CSHINE detector systems (used by stack filtering)
enum DetectorId {
  kCshineSsd = 0,
  kCshineGamma,
  kCshineNeutron,
  kCshineT0Multi,
  kSTOPHERE
};

#endif
