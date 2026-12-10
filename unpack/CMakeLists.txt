set(INCLUDE_DIRECTORIES
  ${BASE_INCLUDE_DIRECTORIES}
  ${CMAKE_SOURCE_DIR}/CshineData
  ${CMAKE_SOURCE_DIR}/ssd
  ${CMAKE_SOURCE_DIR}/gamma
  ${CMAKE_SOURCE_DIR}/neutron
  ${CMAKE_SOURCE_DIR}/unpack
)
include_directories(${INCLUDE_DIRECTORIES})
include_directories(${SYSTEM_INCLUDE_DIRECTORIES})

set(LINK_DIRECTORIES
  ${ROOT_LIBRARY_DIR}
  ${FAIRROOT_LIBRARY_DIR}
)
link_directories(${LINK_DIRECTORIES})

set(SRCS
  CshineVmeRawHit.cxx
  CshineAuxDigi.cxx
  CshineVmeMapping.cxx
  CshineVmeSource.cxx
)

Set(LINKDEF CshineUnpackLinkDef.h)
Set(LIBRARY_NAME CshineUnpack)
Set(DEPENDENCIES Base CshineData CshineSsd CshineGamma CshineNeutron)

GENERATE_LIBRARY()
