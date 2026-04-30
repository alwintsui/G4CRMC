cmake_minimum_required(VERSION 3.16...3.21)
project(G4CRMC VERSION 1.4.4  DESCRIPTION "CRMC interface to Geant4")

set(G4CRMC_VERSION "1.0")
if(NOT CRMC_DIR)
    set(CRMC_DIR $ENV{CRMC_DIR}) #from environment variable CRMC_DIR
endif()
# find Crmc only, no need GeantCrmc CrmcG4
find_library(CRMC_LIBRARY NAMES Crmc PATHS ${CRMC_DIR}/lib NO_DEFAULT_PATH)
if(NOT CRMC_LIBRARY)
    message(FATAL_ERROR "Could not find library: Crmc in ${CRMC_DIR}/lib")
endif()
set(CRMC_FOUND TRUE)
set(CRMC_INCLUDE_DIR ${CRMC_DIR}/include)
if(EXISTS "${CRMC_DIR}/include")
    if(IS_DIRECTORY "${CRMC_DIR}/include/crmc")
        set(CRMC_INCLUDE_DIR "${CRMC_DIR}/include/crmc")
    else()
      set(CRMC_INCLUDE_DIR "${CRMC_DIR}/include")
    endif()
endif()
set(CRMC_ETC_DIR ${CRMC_DIR}/etc)
message(STATUS "CRMC found: ${CRMC_LIBRARY}, ${CRMC_INCLUDE_DIR}")

option(WITH_GEANT4_UIVIS "Build example with Geant4 UI and Vis drivers" ON)
if(WITH_GEANT4_UIVIS)
  find_package(Geant4 REQUIRED ui_all vis_all)
else()
  find_package(Geant4 REQUIRED)
endif()
include(${Geant4_USE_FILE})

set(INCLUDE_INSTALL_DIR include)
set(LIBRARY_INSTALL_DIR lib)

add_library(G4CRMC SHARED G4HadronPhysicsCRMC.cc G4HadronicInelasticModelCRMC.cc)
add_library(Paralux::G4CRMC ALIAS G4CRMC)

target_compile_definitions(G4CRMC PRIVATE ${Geant4_DEFINITIONS})
target_include_directories(G4CRMC 
  PUBLIC ${CRMC_INCLUDE_DIR} 
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<INSTALL_INTERFACE:${INCLUDE_INSTALL_DIR}>
)
target_link_libraries(G4CRMC PUBLIC ${Geant4_LIBRARIES} ${CRMC_LIBRARY})

install(TARGETS G4CRMC
    EXPORT ParaluxTargets
    RUNTIME DESTINATION bin
    LIBRARY DESTINATION ${LIBRARY_INSTALL_DIR}
    ARCHIVE DESTINATION ${LIBRARY_INSTALL_DIR}
    INCLUDES DESTINATION ${INCLUDE_INSTALL_DIR}
)
install(FILES G4HadronPhysicsCRMC.hh G4HadronicInelasticModelCRMC.hh  DESTINATION ${INCLUDE_INSTALL_DIR})
 
include(GenerateExportHeader)
generate_export_header(G4CRMC
    BASE_NAME G4CRMC
    EXPORT_MACRO_NAME G4CRMC_EXPORT
    EXPORT_FILE_NAME "${CMAKE_CURRENT_BINARY_DIR}/G4CRMC_export.h"
)
install(FILES
    ${CMAKE_CURRENT_BINARY_DIR}/G4CRMC_export.h
    DESTINATION ${INCLUDE_INSTALL_DIR}
)