/*
 * mpulse.cpp
 *
 *  Created on: 4 Oct 2016
 *      Author: Holger Schmitz
 */

#include "mpulse.hpp"
// #include "diagnostic.hpp"
// #include "fdtd_kerr.hpp"
// // include "fdtd_plrc.hpp"
// #include "mpiionization.hpp"
// #include "fieldionization.hpp"
// #include "shortpulseinject.hpp"
// #include "plasmacurrent.hpp"
// #include "plasmadensity.hpp"

// #include "../huerto/electromagnetics/em_fields.hpp"
// #include "../huerto/electromagnetics/fieldsolver.hpp"
// #include "../huerto/electromagnetics/fdtd/fdtd_plain.hpp"
// #include "../huerto/electromagnetics/source/plane_wave.hpp"
// #include "../huerto/electromagnetics/source/beam.hpp"
// #include "../huerto/electromagnetics/pml/cpml_border.hpp"
#include "../huerto/maths/functions/core.hpp"
#include "../huerto/constants.hpp"

#include <schnek/parser.hpp>
#include <schnek/decomposition/mpi_cartesian_decomposition.hpp>
#include <schnek/diagnostic/diagnostic.hpp>
#include <schnek/tools/fieldtools.hpp>
#include <schnek/tools/literature.hpp>
#include <schnek/util/logger.hpp>

#include <boost/make_shared.hpp>
#include <boost/foreach.hpp>

#include <mpi.h>

#include <fstream>
#include <string>
#include <unistd.h>

MPulse::MPulse()
{}

void MPulse::initParameters(schnek::BlockParameters &parameters) {
  SimulationContext::initParameters(parameters);
  parameters.addArrayParameter("N", gridSize, 100UL);
  parameters.addArrayParameter("L", size);
  parameters.addParameter("tMax", &tMax);
  parameters.addParameter("cflFactor", &cflFactor, 0.99);
  parameters.addParameter("ignore_initial_time_stagger", (int*)(&ignore_initial_time_stagger), 0);

  registerConstants(parameters);
}

void MPulse::init() {
  globalMax = gridSize - 1UL;

  decomposition = std::make_shared<schnek::MpiCartesianDomainDecomposition<DIMENSION>>();
  decomposition->setGlobalDomain({{0.0}, size});
  decomposition->setGlobalRange({{0UL}, gridSize});
  decomposition->init();

  double minDx = std::numeric_limits<double>::max();
  for (std::size_t i=0; i<DIMENSION; ++i) {
    dx[i] = size[i] / gridSize[i];
    minDx = std::min(dx[i], minDx);
  }
  dt = cflFactor*minDx/clight;

  SimulationContext::init();
  SimulationTaskRunner::init(getChildren());
}

void MPulse::execute()
{
  if (!ignore_initial_time_stagger)
  {
    // for(pFieldSolver f: schnek::BlockContainer<FieldSolver>::childBlocks())
    // {
    //   f->stepSchemeInit(dt);
    // }
  }

  time = 0.0;
  timeStep = 0;
  schnek::DiagnosticManager::instance().setPhysicalTime(&time);
  schnek::DiagnosticManager::instance().setTimeCounter(&timeStep);

  while (time<=tMax) {
    executeTasks("pre-diagnostic");
    schnek::DiagnosticManager::instance().execute();

    if (getDecomposition().master()) {
      schnek::Logger::instance().out() <<"Time "<< time << " " << dt << std::endl;
    }

    // for(pFieldSolver f: schnek::BlockContainer<FieldSolver>::childBlocks())
    // {
    //   f->stepScheme(dt);
    // }
    executeTasks("ionization");

    time += dt;
    ++timeStep;
  }

  timeStep = -(1UL);
  executeTasks("pre-diagnostic");
  schnek::DiagnosticManager::instance().execute();
}

int main (int argc, char** argv) {

  MPI_Init(&argc, &argv);

  try
  {
    schnek::BlockClasses blocks;

    blocks.registerBlock("mpulse").setClass<MPulse>();
//     blocks("EMFields").setClass<EMFields>();
//     blocks("FDTD_Plain").setClass<FDTD_Plain>();
//     blocks("FDTD_Kerr").setClass<FDTD_Kerr>();
//     blocks("FDTD_KerrAverage").setClass<FDTD_KerrAverage>();
//     // blocks("FDTD_PLRC").setClass<FDTD_PLRCLin>();
//     // blocks("FDTD_PLRC_Nonlinear").setClass<FDTD_PLRCNonlin>();
//     blocks("FieldDiag").setClass<MPulseFieldDiagnostic>();
//     blocks("GridDiag").setClass<MPulseGridDiagnostic>();
//     blocks("SliceDiag").setClass<SliceDiagnostic>();
//     blocks("CPMLBorder").setClass<CPMLBorder>();
//     blocks("ShortPulseInject").setClass<ShortPulseInject>();
//     blocks("PlaneWaveSource").setClass<PlaneWaveSource>();
//     blocks("PlaneGaussSource").setClass<PlaneGaussSource>();
// #ifndef HUERTO_ONE_DIM
//     blocks("GaussBeamSource").setClass<GaussBeamSource>();
// #endif

//     blocks("PlasmaCurrent").setClass<PlasmaCurrentBlock>();
//     blocks("PlasmaDensity").setClass<PlasmaDensity>();
//     blocks("NeutralDensity").setClass<NeutralDensity>();

//     blocks("MPIIonization").setClass<MPIIonization>();
//     blocks("FieldIonization").setClass<FieldIonization>();

//     blocks("mpulse").addChildren("EMFields")
//         ("FDTD_Plain")("FDTD_Kerr")("FDTD_KerrAverage")("FDTD_PLRC")("FDTD_PLRC_Nonlinear")
//         ("FieldDiag")("GridDiag")("SliceDiag")
//         ("PlasmaDensity")("NeutralDensity")
//         ("ignore_initial_time_stagger")
//         ("MPIIonization")("FieldIonization");

//     blocks("FDTD_Plain").addChildren("CPMLBorder")
//         ("PlasmaCurrent")
// #ifndef HUERTO_ONE_DIM
//         ("GaussBeamSource")
// #endif
//         ("PlaneWaveSource")("PlaneGaussSource");

//     blocks("FDTD_Kerr").addChildren("CPMLBorder")
//         ("PlasmaCurrent")
// #ifndef HUERTO_ONE_DIM
//         ("GaussBeamSource")
// #endif
//         ("PlaneWaveSource")("PlaneGaussSource");

//     blocks("FDTD_KerrAverage").addChildren("CPMLBorder")
//         ("PlasmaCurrent")
// #ifndef HUERTO_ONE_DIM
//         ("GaussBeamSource")
// #endif
//         ("PlaneWaveSource")("PlaneGaussSource");


//     blocks("FDTD_PLRC").addChildren("CPMLBorder")
//         ("PlasmaCurrent")
// #ifndef HUERTO_ONE_DIM
//         ("GaussBeamSource")
// #endif
//         ("ShortPulseInject")
//         ("PlaneWaveSource")("PlaneGaussSource")
//         ("PlasmaCurrent");


//     blocks("FDTD_PLRC_Nonlinear").addChildren("CPMLBorder")
// #ifndef HUERTO_ONE_DIM
//         ("GaussBeamSource")
// #endif
//         ("ShortPulseInject")
//         ("PlaneWaveSource")("PlaneGaussSource")
//         ("PlasmaCurrent");

    std::ifstream in("mpulse.setup");
    if (!in) throw std::string("Could not open file 'mpulse.setup'");

    schnek::Parser P("mpulse", "mpulse", blocks);
    registerCMath(P.getFunctionRegistry());
    // registerCoreFunctions(P.getFunctionRegistry());

    //P.getFunctionRegistry().registerFunction("random",randomRange);

    schnek::pBlock application = P.parse(in);

    MPulse &mpulse = dynamic_cast<MPulse&>(*application);
    mpulse.initAll();

    if (mpulse.getDecomposition().master())
    {
      std::ofstream referencesText("information.tex");
      std::ofstream referencesBib("references.bib");

      schnek::LiteratureManager::instance().writeInformation(referencesText,"references.bib");
      schnek::LiteratureManager::instance().writeBibTex(referencesBib);
      referencesText.close();
      referencesBib.close();
    }

    mpulse.execute();
  }
  catch (schnek::ParserError &e)
  {
    std::cerr << "Parse error in " << e.getFilename() << " at line "
        << e.getLine() << ": " << e.message << std::endl;
    return -1;
  }
  catch (schnek::VariableNotInitialisedException &e)
  {
    std::cerr << "Variable was not initialised: " << e.getVarName() << std::endl;
    return -1;
  }
  catch (schnek::EvaluationException &e)
  {
    std::cerr << "Error in evaluation: " << e.getMessage() << std::endl;
    return -1;
  }
  catch (schnek::VariableNotFoundException &e)
  {
    std::cerr << "Error: " << e.getMessage() << std::endl;
    return -1;
  }
  catch (SchnekException &e)
  {
    std::cerr << "An error occured" << std::endl;
    return -1;
  }
  catch (std::string &err)
  {
    std::cerr << "FATAL ERROR: " << err << std::endl;
    return -1;
  }

  MPI_Finalize();

  return 0;
}

// end of main
