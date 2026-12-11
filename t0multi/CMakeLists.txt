set(INCLUDE_DIRECTORIES
  ${BASE_INCLUDE_DIRECTORIES}
  ${CMAKE_SOURCE_DIR}/CshineData
  ${CMAKE_SOURCE_DIR}/t0multi
)
include_directories(${INCLUDE_DIRECTORIES})
include_directories(${SYSTEM_INCLUDE_DIRECTORIES})

set(LINK_DIRECTORIES
  ${ROOT_LIBRARY_DIR}
  ${FAIRROOT_LIBRARY_DIR}
)
link_directories(${LINK_DIRECTORIES})

set(SRCS
  CshineT0MultiPoint.cxx
  CshineT0MultiDigi.cxx
  CshineT0Multi.cxx
  CshineT0MultiDigitizer.cxx
)

Set(LINKDEF CshineT0MultiLinkDef.h)
Set(LIBRARY_NAME CshineT0Multi)
Set(DEPENDENCIES Base CshineData)

GENERATE_LIBRARY()
