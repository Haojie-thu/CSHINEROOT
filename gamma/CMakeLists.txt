set(INCLUDE_DIRECTORIES
  ${BASE_INCLUDE_DIRECTORIES}
  ${CMAKE_SOURCE_DIR}/CshineData
  ${CMAKE_SOURCE_DIR}/gamma
)
include_directories(${INCLUDE_DIRECTORIES})
include_directories(${SYSTEM_INCLUDE_DIRECTORIES})

set(LINK_DIRECTORIES
  ${ROOT_LIBRARY_DIR}
  ${FAIRROOT_LIBRARY_DIR}
)
link_directories(${LINK_DIRECTORIES})

set(SRCS
  CshineGamma.cxx
  CshineGammaPoint.cxx
  CshineGammaDigi.cxx
  CshineGammaDigitizer.cxx
)

Set(LINKDEF CshineGammaLinkDef.h)
Set(LIBRARY_NAME CshineGamma)
Set(DEPENDENCIES Base CshineData Geom)

GENERATE_LIBRARY()
