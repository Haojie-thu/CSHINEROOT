 # Create a library called "libCshineData" 

set(INCLUDE_DIRECTORIES
${BASE_INCLUDE_DIRECTORIES}
${CMAKE_SOURCE_DIR}/CshineData
)

include_directories( ${INCLUDE_DIRECTORIES})
include_directories(${SYSTEM_INCLUDE_DIRECTORIES})

set(LINK_DIRECTORIES
${ROOT_LIBRARY_DIR}
${FAIRROOT_LIBRARY_DIR}
${CMAKE_SOURCE_DIR}/CshineData

)
 
link_directories( ${LINK_DIRECTORIES})

set(SRCS
CshineStack.cxx 
CshineMCTrack.cxx
)

Set(HEADERS )
Set(LINKDEF MCStackLinkDef.h)
Set(LIBRARY_NAME CshineData)
Set(DEPENDENCIES Base EG Physics Core)

GENERATE_LIBRARY()

