//==========================================================================
//  AIDA Detector description implementation 
//--------------------------------------------------------------------------
// Copyright (C) Organisation europeenne pour la Recherche nucleaire (CERN)
// All rights reserved.
//
// For the licensing terms see $DD4hepINSTALL/LICENSE.
// For the list of contributors see $DD4hepINSTALL/doc/CREDITS.
//
// Author     : A.Sailer
//
//=========================================================================

// Class include file
#include "Geant4EventSeed.h"

// Framework include files
#include <DD4hep/InstanceCount.h>
#include <DD4hep/Printout.h>

#include <DDG4/Factories.h>

#include <CLHEP/Random/Random.h>
#include <CLHEP/Random/RandomEngine.h>

//Geant includes
#include <G4Event.hh>
#include <G4Run.hh>
#include <G4RunManager.hh>

using namespace dd4hep::sim;

/// Standard constructor
Geant4EventSeed::Geant4EventSeed(Geant4Context* c, const std::string& typ) : Geant4GeneratorAction(c, typ),
									     m_initialSeed(0),
									     m_type(typ)
{
  declareProperty("InitialSeed", m_initialSeed);
  InstanceCount::increment(this);
}

/// Default destructor
Geant4EventSeed::~Geant4EventSeed() {
  InstanceCount::decrement(this);
}

/// Reseed the random engine of the calling thread from (initial seed, event ID, run ID)
void Geant4EventSeed::operator()(G4Event* evt) {
  // The engine Geant4 uses in this thread. In multi-threaded mode every worker has its own
  // engine; G4WorkerRunManager has already reseeded it for this event from the master's seed
  // queue, keyed on the Geant4 event ID it handed out. The input readers that run before this
  // action renumber the event to its index in the input file, so the stream is set here, from
  // the final event ID, before any generator action draws a random number.
  CLHEP::HepRandomEngine* engine = CLHEP::HepRandom::getTheEngine();
  const G4Run* run = G4RunManager::GetRunManager()->GetCurrentRun();
  unsigned int runID   = run ? run->GetRunID() : 0;
  unsigned int eventID = evt->GetEventID();
  unsigned int initialSeed = (unsigned int) m_initialSeed;
  unsigned int newSeed = hash( initialSeed, eventID, runID );

  dd4hep::printout( dd4hep::INFO, m_type,
		    "At generation: eventID=%u, runID=%u initialSeed=%u, newSeed=%u" ,
		    eventID, runID, initialSeed, newSeed );

  engine->setSeed( newSeed, 0 );

  if ( dd4hep::printLevel() <= dd4hep::DEBUG ) {
    engine->showStatus();
  }
}

DECLARE_GEANT4ACTION(Geant4EventSeed)
