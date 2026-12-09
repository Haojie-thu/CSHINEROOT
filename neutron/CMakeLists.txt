set(INCLUDE_DIRECTORIES
  ${BASE_INCLUDE_DIRECTORIES}
  ${CMAKE_SOURCE_DIR}/CshineData
  ${CMAKE_SOURCE_DIR}/neutron
)
include_directories(${INCLUDE_DIRECTORIES})
include_directories(${SYSTEM_INCLUDE_DIRECTORIES})

set(LINK_DIRECTORIES
  ${ROOT_LIBRARY_DIR}
  ${FAIRROOT_LIBRARY_DIR}
)
link_directories(${LINK_DIRECTORIES})

set(SRCS
  CshineNeutron.cxx
  CshineNeutronPoint.cxx
  CshineNeutronDigi.cxx
  CshineNeutronDigitizer.cxx
)

Set(LINKDEF CshineNeutronLinkDef.h)
Set(LIBRARY_NAME CshineNeutron)
Set(DEPENDENCIES Base CshineData Geom)

GENERATE_LIBRARY()
