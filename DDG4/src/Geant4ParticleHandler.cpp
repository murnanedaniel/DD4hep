//==========================================================================
//  AIDA Detector description implementation 
//--------------------------------------------------------------------------
// Copyright (C) Organisation europeenne pour la Recherche nucleaire (CERN)
// All rights reserved.
//
// For the licensing terms see $DD4hepINSTALL/LICENSE.
// For the list of contributors see $DD4hepINSTALL/doc/CREDITS.
//
// Author     : M.Frank
//
//==========================================================================

// Framework include files
#include <DD4hep/Primitives.h>
#include <DD4hep/InstanceCount.h>
#include <DDG4/Geant4StepHandler.h>
#include <DDG4/Geant4TrackHandler.h>
#include <DDG4/Geant4EventAction.h>
#include <DDG4/Geant4SensDetAction.h>
#include <DDG4/Geant4TrackingAction.h>
#include <DDG4/Geant4SteppingAction.h>
#include <DDG4/Geant4ParticleHandler.h>
#include <DDG4/Geant4ParticleInformation.h>
#include <DDG4/Geant4UserParticleHandler.h>

// Geant4 include files
#include <G4Step.hh>
#include <G4Track.hh>
#include <G4Event.hh>
#include <G4TrackStatus.hh>
#include <G4PrimaryVertex.hh>
#include <G4PrimaryParticle.hh>
#include <G4TrackingManager.hh>
#include <G4ParticleDefinition.hh>
#include <CLHEP/Units/SystemOfUnits.h>

// C/C++ include files
#include <set>
#include <vector>
#include <algorithm>

using namespace dd4hep::sim;
using PropertyMask = dd4hep::detail::ReferenceBitMask<int>;

/// Track identifiers from 0 up to this limit are in the array of TrackRecords. A test build can lower it.
#ifndef DDG4_TRACK_RECORD_LIMIT
#define DDG4_TRACK_RECORD_LIMIT (1<<28)
#endif

/// Stored particle and ancestor of every G4Track of an event
/**
 *  Geant4 numbers the tracks of an event consecutively from 1. An array indexed by the
 *  track identifier therefore has no holes worth mentioning, and a lookup is one access.
 *  Other identifiers are kept in a map: the tracks postponed from the last event have
 *  negative ones.
 *
 *  With DDG4_CHECK_TRACK_RECORD (test build) two std::map are filled in parallel
 *  and compared with the records.
 */
class Geant4ParticleHandler::TrackRecords  {
  struct Record  {
    /// Stored particle of the track, if any
    Particle* particle = nullptr;
    /// G4Track identifier of an ancestor (of the track itself if it is stored)
    int       ancestor = Geant4ParticleMap::NO_EQUIVALENT;
  };
  std::vector<Record>  m_records;
  std::map<int,Record> m_others;

  Record& record(int g4_id)  {
    if ( g4_id < 0 || g4_id >= DDG4_TRACK_RECORD_LIMIT )
      return m_others[g4_id];
    if ( g4_id >= size() )
      m_records.resize(std::size_t(g4_id) + 1);
    return m_records[g4_id];
  }
  const Record* find(int g4_id)  const  {
    if ( g4_id >= 0 && g4_id < size() ) return &m_records[g4_id];
    if ( m_others.empty() ) return nullptr;
    auto i = m_others.find(g4_id);
    return i == m_others.end() ? nullptr : &(*i).second;
  }

public:
  /// Size of the array: largest track identifier in it plus one
  int size()  const  {  return int(m_records.size());  }
  /// Stored particle of a track or null
  Particle* particle(int g4_id)  const  {
    const Record* r = find(g4_id);
    return r ? r->particle : nullptr;
  }
  /// Ancestor of a track or NO_EQUIVALENT
  int ancestor(int g4_id)  const  {
    const Record* r = find(g4_id);
    return r ? r->ancestor : Geant4ParticleMap::NO_EQUIVALENT;
  }
  /// Call func(track identifier, particle, ancestor) for all records in ascending order of the identifier
  template <typename FUNC> void forEach(FUNC&& func)  const  {
    auto i = m_others.begin();
    for( ; i != m_others.end() && (*i).first < 0; ++i )
      func((*i).first, (*i).second.particle, (*i).second.ancestor);
    for( int id = 0; id < size(); ++id )
      func(id, m_records[id].particle, m_records[id].ancestor);
    for( ; i != m_others.end(); ++i )
      func((*i).first, (*i).second.particle, (*i).second.ancestor);
  }

#ifndef DDG4_CHECK_TRACK_RECORD
  void setParticle(int g4_id, Particle* value)  {  record(g4_id).particle = value;  }
  void setAncestor(int g4_id, int value)        {  record(g4_id).ancestor = value;  }
  void clear()                                  {  m_records.clear(); m_others.clear();  }
  void check(const char* )  const               {                                   }
  void check(const Geant4ParticleHandler& )  const  {                               }
#else
  ParticleMap      m_particles;
  TrackEquivalents m_ancestors;

  void setParticle(int g4_id, Particle* value)  {
    // If an insertion throws, the record is unchanged
    Record& r = record(g4_id);
    if ( value ) m_particles[g4_id] = value;
    else m_particles.erase(g4_id);
    r.particle = value;
  }
  void setAncestor(int g4_id, int value)  {
    record(g4_id).ancestor = value;
    m_ancestors[g4_id] = value;
  }
  void clear()  {
    m_records.clear();
    m_others.clear();
    m_particles.clear();
    m_ancestors.clear();
  }
  /// Compare the records with the maps
  void check(const char* tag)  const  {
    std::size_t particles = 0, ancestors = 0;
    forEach([&](int i, Particle* p, int a)  {
      auto ip = m_particles.find(i);
      auto ia = m_ancestors.find(i);
      if ( p != (ip == m_particles.end() ? nullptr : (*ip).second) )
        dd4hep::except("Geant4ParticleHandler","+++ Track record check %s: particle of track %d differs.",tag,i);
      if ( a != (ia == m_ancestors.end() ? Geant4ParticleMap::NO_EQUIVALENT : (*ia).second) )
        dd4hep::except("Geant4ParticleHandler","+++ Track record check %s: ancestor of track %d differs.",tag,i);
      if ( p ) ++particles;
      if ( a != Geant4ParticleMap::NO_EQUIVALENT ) ++ancestors;
    });
    if ( particles != m_particles.size() || ancestors != m_ancestors.size() )
      dd4hep::except("Geant4ParticleHandler","+++ Track record check %s: number of entries differs.",tag);
    printout(ALWAYS,"Geant4ParticleHandler","+++ Track record check %s: %ld tracks and %ld particles agree, %ld outside the array.",
             tag,long(ancestors),long(particles),long(m_others.size()));
  }
  /// Compare the identifiers of the equivalent particles with those from the maps, every chain followed from its start
  void check(const Geant4ParticleHandler& handler)  const  {
    long expected = 0, found = 0;
    for( const auto& a : m_ancestors )  {
      int g4_equiv = a.first;
      ParticleMap::const_iterator ip;
      while( (ip=m_particles.find(g4_equiv)) == m_particles.end() )  {
        auto ia = m_ancestors.find(g4_equiv);
        if ( ia == m_ancestors.end() ) break;
        g4_equiv = (*ia).second;
      }
      const int id = ip == m_particles.end() ? Geant4ParticleMap::NO_EQUIVALENT : (*ip).second->id;
      if ( handler.equivalentParticle(a.first) != id )
        dd4hep::except("Geant4ParticleHandler","+++ Track record check: equivalent particle of track %d is %d, expected %d.",
               a.first,handler.equivalentParticle(a.first),id);
      if ( id != Geant4ParticleMap::NO_EQUIVALENT ) ++expected;
    }
    for( int id : handler.m_equivalentIDs )
      if ( id != Geant4ParticleMap::NO_EQUIVALENT ) ++found;
    found += long(handler.m_equivalentOthers.size());
    if ( found != expected )
      dd4hep::except("Geant4ParticleHandler","+++ Track record check: number of equivalent particles differs.");
    printout(ALWAYS,"Geant4ParticleHandler","+++ Track record check after rebase: %ld equivalent particles agree.",found);
  }
#endif
};

/// Standard constructor
Geant4ParticleHandler::Geant4ParticleHandler(Geant4Context* ctxt, const std::string& nam)
  : Geant4GeneratorAction(ctxt,nam), Geant4MonteCarloTruth(),
    m_ownsParticles(false), m_userHandler(0), m_primaryMap(0), m_tracks(new TrackRecords())
{
  InstanceCount::increment(this);
  //generatorAction().adopt(this);
  eventAction().callAtBegin(this,    &Geant4ParticleHandler::beginEvent);
  eventAction().callAtEnd(this,      &Geant4ParticleHandler::endEvent);
  trackingAction().callAtFinal(this, &Geant4ParticleHandler::end,CallbackSequence::FRONT);
  trackingAction().callUpFront(this, &Geant4ParticleHandler::begin,CallbackSequence::FRONT);
  steppingAction().call(this,        &Geant4ParticleHandler::step);
  m_globalParticleID = 0;
  declareProperty("PrintEndTracking",      m_printEndTracking = false);
  declareProperty("PrintStartTracking",    m_printStartTracking = false);
  declareProperty("KeepAllParticles",      m_keepAll = false);
  declareProperty("SaveProcesses",         m_processNames);
  declareProperty("MinimalKineticEnergy",  m_kinEnergyCut = 100e0*CLHEP::MeV);
  declareProperty("MinDistToParentVertex", m_minDistToParentVertex = 2.2e-14*CLHEP::mm);//default tolerance for g4ThreeVector isNear
  m_needsControl = true;
}

/// No default constructor
Geant4ParticleHandler::Geant4ParticleHandler()
  : Geant4GeneratorAction(0,""), Geant4MonteCarloTruth(),
    m_ownsParticles(false), m_userHandler(0), m_primaryMap(0), m_tracks(new TrackRecords())
{
  m_globalParticleID = 0;
  declareProperty("PrintEndTracking",      m_printEndTracking = false);
  declareProperty("PrintStartTracking",    m_printStartTracking = false);
  declareProperty("KeepAllParticles",      m_keepAll = false);
  declareProperty("SaveProcesses",         m_processNames);
  declareProperty("MinimalKineticEnergy",  m_kinEnergyCut = 100e0*CLHEP::MeV);
  declareProperty("MinDistToParentVertex", m_minDistToParentVertex = 2.2e-14*CLHEP::mm);//default tolerance for g4ThreeVector isNear
  m_needsControl = true;
}

/// Default destructor
Geant4ParticleHandler::~Geant4ParticleHandler()  {
  clear();
  detail::releasePtr(m_userHandler);
  InstanceCount::decrement(this);
}

/// No assignment operator
Geant4ParticleHandler& Geant4ParticleHandler::operator=(const Geant4ParticleHandler&) {
  return *this;
}

/// Adopt the user particle handler
bool Geant4ParticleHandler::adopt(Geant4Action* action)    {
  if ( action )   {
    if ( !m_userHandler )  {
      if ( Geant4UserParticleHandler* h = dynamic_cast<Geant4UserParticleHandler*>(action) )  {
        m_userHandler = h;
        m_userHandler->addRef();
        return true;
      }
      except("Cannot add an invalid user particle handler object [Invalid-object-type].");
    }
    except("Cannot add an user particle handler object [Object-exists].");
  }
  except("Cannot add an invalid user particle handler object [NULL-object].");
  return false;
}

/// Clear particle maps
void Geant4ParticleHandler::clear()  {
  detail::releaseObjects(m_particleMap);
  m_particleMap.clear();
  m_tracks->forEach([](int, Particle* p, int) { if ( p ) p->release(); });
  // m_suspendedPM should already be empty and cleared...
  assert(m_suspendedPM.empty() && "There was something wrong with the particle record treatment, please open a bug report!");
  m_tracks->clear();
  m_storedTracks.clear();
  m_equivalentIDs.clear();
  m_equivalentOthers.clear();
}

/// Mark a Geant4 track to be kept for later MC truth analysis
void Geant4ParticleHandler::mark(const G4Track* track, int reason)   {
  if ( track )   {
    if ( reason != 0 )  {
      PropertyMask(m_currTrack.reason).set(reason);
      return;
    }
  }
  except("Cannot mark the G4Track if the pointer is invalid!");
}

/// Store a track produced in a step to be kept for later MC truth analysis
void Geant4ParticleHandler::mark(const G4Step* step_value, int reason)   {
  if ( step_value )  {
    mark(step_value->GetTrack(),reason);
    return;
  }
  except("Cannot mark the G4Track if the step-pointer is invalid!");
}

/// Mark a Geant4 track of the step to be kept for later MC truth analysis
void Geant4ParticleHandler::mark(const G4Step* step_value)   {
  if ( step_value )  {
    mark(step_value->GetTrack());
    return;
  }
  except("Cannot mark the G4Track if the step-pointer is invalid!");
}

/// Mark a Geant4 track of the step to be kept for later MC truth analysis
void Geant4ParticleHandler::mark(const G4Track* track)   {
  PropertyMask mask(m_currTrack.reason);
  mask.set(G4PARTICLE_CREATED_HIT);
  /// Check if the track origines from the calorimeter.
  // If yes, flag it, because it is a candidate for removal.
  G4LogicalVolume*       vol = track->GetVolume()->GetLogicalVolume();
  G4VSensitiveDetector*   g4 = vol->GetSensitiveDetector();
  Geant4ActionSD* sd = dynamic_cast<Geant4ActionSD*>(g4);
  std::string typ = sd ? sd->sensitiveType() : std::string();
  if ( typ == "calorimeter" )
    mask.set(G4PARTICLE_CREATED_CALORIMETER_HIT);
  else if ( typ == "tracker" )
    mask.set(G4PARTICLE_CREATED_TRACKER_HIT);
  else // Assume by default "tracker"
    mask.set(G4PARTICLE_CREATED_TRACKER_HIT);

  //Geant4ParticleHandle(&m_currTrack).dump4(outputLevel(),vol->GetName(),"hit created by particle");
}

/// Event generation action callback
void Geant4ParticleHandler::operator()(G4Event* event)  {
  typedef Geant4MonteCarloTruth _MC;
  debug("+++ Event:%d Add EVENT extension of type Geant4ParticleHandler.....",event->GetEventID());
  context()->event().addExtension((_MC*)this, false);
  clear();
  /// Call the user particle handler
  if ( m_userHandler )  {
    m_userHandler->generate(event, this);
  }
}

/// User stepping callback
void Geant4ParticleHandler::step(const G4Step* step_value, G4SteppingManager* mgr)   {
  typedef std::vector<const G4Track*> _Sec;
  ++m_currTrack.steps;
  if ( (m_currTrack.reason&G4PARTICLE_ABOVE_ENERGY_THRESHOLD) )  {
    //
    // Tracks below the energy threshold are NOT stored.
    // If these tracks produce hits or are selected due to another signature,
    // this criterium will anyhow take precedence.
    //
    const _Sec* sec=step_value->GetSecondaryInCurrentStep();
    if ( not sec->empty() )  {
      PropertyMask(m_currTrack.reason).set(G4PARTICLE_HAS_SECONDARIES);
    }
  }
  /// Update of the particle using the user handler
  if ( m_userHandler )  {
    m_userHandler->step(step_value, mgr, m_currTrack);
  }
}

/// Pre-track action callback
void Geant4ParticleHandler::begin(const G4Track* track)   {
  Geant4TrackHandler   h(track);
  double               kine = h.kineticEnergy();
  G4ThreeVector        mom = h.momentum();
  const G4ThreeVector& v = h.vertex();
  int                  reason = (kine > m_kinEnergyCut) ? G4PARTICLE_ABOVE_ENERGY_THRESHOLD : 0;
  const G4PrimaryParticle* prim = h.primary();
  Particle* prim_part = 0;

  // if particles are not tracked to the end, we pick up where we stopped previously
  if (m_haveSuspended) {
    //primary particles are already in the particle map, we don't have to store them in another map
    if(Particle* stored = m_tracks->particle(h.id())) {
      m_currTrack.get_data(*stored);
      return;
    }
    //other particles might not be in the particleMap yet, so we take them from here
    auto existingParticle = m_suspendedPM.find(h.id());
    if(existingParticle != m_suspendedPM.end()) {
      m_currTrack.get_data(*(existingParticle->second));
      // make sure we delete a suspended particle in the map, fill it back later...
      delete (*existingParticle).second;
      m_suspendedPM.erase(existingParticle);
      return;
    }
  }

  if ( prim )   {
    prim_part = m_primaryMap->get(prim);
    if ( !prim_part )  {
      except("+++ Tracking preaction: Primary particle without generator particle!");
    }
    reason |= (G4PARTICLE_PRIMARY|G4PARTICLE_ABOVE_ENERGY_THRESHOLD);
    m_tracks->setParticle(h.id(), prim_part);
    prim_part->addRef();
  }

  if ( prim_part )   {
    m_currTrack.id           = prim_part->id;
    m_currTrack.reason       = prim_part->reason|reason;
    m_currTrack.mask         = prim_part->mask;
    m_currTrack.status       = prim_part->status;
    m_currTrack.genStatus    = prim_part->genStatus;
    m_currTrack.spin[0]      = prim_part->spin[0];
    m_currTrack.spin[1]      = prim_part->spin[1];
    m_currTrack.spin[2]      = prim_part->spin[2];
    m_currTrack.colorFlow[0] = prim_part->colorFlow[0];
    m_currTrack.colorFlow[1] = prim_part->colorFlow[1];
    m_currTrack.parents      = prim_part->parents;
    m_currTrack.daughters    = prim_part->daughters;
    m_currTrack.pdgID        = prim_part->pdgID;
    m_currTrack.mass         = prim_part->mass;
    m_currTrack.charge       = int(3.0 * h.charge());
  }
  else  {
    m_currTrack.id           = m_globalParticleID;
    m_currTrack.reason       = reason;
    m_currTrack.mask         = 0;
    m_currTrack.status       = G4PARTICLE_SIM_CREATED;
    m_currTrack.genStatus    = 0;
    m_currTrack.spin[0]      = 0;
    m_currTrack.spin[1]      = 0;
    m_currTrack.spin[2]      = 0;
    m_currTrack.colorFlow[0] = 0;
    m_currTrack.colorFlow[1] = 0;
    m_currTrack.parents.clear();
    m_currTrack.daughters.clear();
    m_currTrack.pdgID        = h.pdgID();
    m_currTrack.mass         = h.mass();
    m_currTrack.charge       = int(3.0 * h.charge());
    ++m_globalParticleID;
  }
  m_currTrack.steps       = 0;
  m_currTrack.secondaries = 0;
  m_currTrack.g4Parent    = h.parent();
  m_currTrack.originalG4ID= h.id();
  m_currTrack.process     = h.creatorProcess();
  m_currTrack.time        = h.globalTime();
  m_currTrack.vsx         = v.x();
  m_currTrack.vsy         = v.y();
  m_currTrack.vsz         = v.z();
  m_currTrack.vex         = 0.0;
  m_currTrack.vey         = 0.0;
  m_currTrack.vez         = 0.0;
  m_currTrack.psx         = mom.x();
  m_currTrack.psy         = mom.y();
  m_currTrack.psz         = mom.z();
  m_currTrack.pex         = 0.0;
  m_currTrack.pey         = 0.0;
  m_currTrack.pez         = 0.0;
  // If the creator process of the track is in the list of process products to be kept, set the proper flag
  if ( m_currTrack.process )  {
    Processes::iterator i=find(m_processNames.begin(),m_processNames.end(),m_currTrack.process->GetProcessName());
    if ( i != m_processNames.end() )  {
      PropertyMask(m_currTrack.reason).set(G4PARTICLE_KEEP_PROCESS);
    }
  }
  if ( m_keepAll )  {
    PropertyMask(m_currTrack.reason).set(G4PARTICLE_KEEP_ALWAYS);
  }

  /// Initial update of the particle using the user handler
  if ( m_userHandler )  {
    m_userHandler->begin(track, m_currTrack);
  }
}

/// Post-track action callback
void Geant4ParticleHandler::end(const G4Track* track)   {
  Geant4TrackHandler h(track);
  Geant4ParticleHandle ph(&m_currTrack);
  const int g4_id = h.id();

  int track_reason = m_currTrack.reason;
  PropertyMask mask(m_currTrack.reason);
  // Update vertex end point and final momentum
  G4ThreeVector mom = track->GetMomentum();
  const G4ThreeVector& pos = track->GetPosition();
  ph->pex = mom.x();
  ph->pey = mom.y();
  ph->pez = mom.z();
  ph->vex = pos.x();
  ph->vey = pos.y();
  ph->vez = pos.z();

  // Set the simulator status bits
  PropertyMask simStatus(m_currTrack.status);

  // check if the last step ended on the worldVolume boundary
  const G4Step* theLastStep = track->GetStep();
  G4StepPoint* theLastPostStepPoint = NULL;
  if(theLastStep) theLastPostStepPoint = theLastStep->GetPostStepPoint();
  if( theLastPostStepPoint &&
      ( theLastPostStepPoint->GetStepStatus() == fWorldBoundary //particle left world volume
	//|| theLastPostStepPoint->GetStepStatus() == fGeomBoundary
      )
    ) {
    simStatus.set(G4PARTICLE_SIM_LEFT_DETECTOR);
  }

  if(track->GetKineticEnergy() <= 0.) {
    simStatus.set(G4PARTICLE_SIM_STOPPED);
  }

  /// Final update of the particle using the user handler
  if ( m_userHandler )  {
    m_userHandler->end(track, m_currTrack);
  }
 
  // These are candidate tracks with a probability to be stored due to their properties:
  // - primary particle
  // - hits created
  // - secondaries
  // - above energy threshold
  // - to be kept due to creator process
  // - to be kept due to user information of type 'Geant4ParticleInformation' stored in the G4Track
  //
  Geant4ParticleInformation* track_info =
    dynamic_cast<Geant4ParticleInformation*>(track->GetUserInformation());
  if ( !mask.isNull() || track_info )   {
    m_tracks->setAncestor(g4_id, g4_id);
    Particle* part = m_tracks->particle(g4_id);
    if ( mask.isSet(G4PARTICLE_PRIMARY) )   {
      ph.dump2(outputLevel()-1,name(),"Add Primary",h.id(),part!=nullptr);
    }
    // Create a new MC particle from the current track information saved in the pre-tracking action
    if ( !part )  {
      auto new_part = std::make_unique<Particle>();
      m_tracks->setParticle(g4_id, new_part.get());
      part = new_part.release();
    }
    if ( track_info )  {
      mask.set(G4PARTICLE_KEEP_USER);
      part->extension.reset(track_info->release());
    }
    part->get_data(m_currTrack);
  }
  else   {
    // These are tracks without any special properties.
    //
    // We will not store them on the record, but have to memorise the
    // track identifier in order to restore the history for the created hits.
    int pid = m_currTrack.g4Parent;
    // Need to find the last stored particle and OR this particle's mask
    // with the mask of the last stored particle
    Particle* part = m_tracks->particle(pid);
    while( !part )  {
      const int next = m_tracks->ancestor(pid);
      if ( next == Geant4ParticleMap::NO_EQUIVALENT ) break;  // ERROR
      pid  = next;
      part = m_tracks->particle(pid);
    }
    if ( part )  {
      part->reason |= track_reason;
      // Store the stored ancestor itself instead of the direct parent (path compression).
      // While every track of the event so far ended for good, every ancestor has finished
      // tracking, so the tracks skipped here never enter the particle map, and the chain
      // walks of later tracks and of rebaseSimulatedTracks end on the same particle.
      // After a track ended with a status that lets Geant4 resume it (fSuspend,
      // fSuspendAndWait, fStopButAlive, ...) its descendants can run before it is
      // resumed and stored, so the direct parent is stored for the rest of the event.
      m_tracks->setAncestor(g4_id, (m_haveResumable || m_haveSuspended) ? m_currTrack.g4Parent : pid);
    }
    else  {
      m_tracks->setAncestor(g4_id, m_currTrack.g4Parent);
      ph.dumpWithVertex(outputLevel()+3,name(),"FATAL: No real particle parent present");
    }
  }

  const G4TrackStatus end_status = track->GetTrackStatus();
  if ( end_status != fStopAndKill && end_status != fKillTrackAndSecondaries )  {
    m_haveResumable = true;
  }
  if(track->GetTrackStatus() == fSuspend) {
    m_haveSuspended = true;
    //track is already in particle map, we pick it up from there in begin again
    if(m_tracks->particle(g4_id)) return;
    //track is not already stored, keep it in special map
    auto iPart = m_suspendedPM.emplace(g4_id, new Particle());
    (iPart.first->second)->get_data(m_currTrack);
    return; // we trust that we eventually return to this function with another status and go on then
  }

}

/// Pre-event action callback
void Geant4ParticleHandler::beginEvent(const G4Event* event)  {
  Geant4PrimaryInteraction* interaction = context()->event().extension<Geant4PrimaryInteraction>();
  info("+++ Event %d Begin event action. Access event related information.",event->GetEventID());
  m_primaryMap = context()->event().extension<Geant4PrimaryMap>();
  m_globalParticleID = interaction->nextPID();
  m_particleMap.clear();
  m_tracks->clear();
  m_haveResumable = false;
  /// Call the user particle handler
  if ( m_userHandler )  {
    m_userHandler->begin(event);
  }
}

/// Debugging: Dump Geant4 particle map
void Geant4ParticleHandler::dumpMap(const char* tag)  const  {
  const std::string& n = name();
  Geant4ParticleHandle::header4(INFO,n,tag);
  // Before rebaseSimulatedTracks the particles are in the track records, afterwards in the map
  m_tracks->forEach([&](int, Particle* p, int) { if ( p ) Geant4ParticleHandle(p).dump4(INFO,n,tag); });
  for( const auto& p : m_particleMap )  {
    Geant4ParticleHandle(p.second).dump4(INFO,n,tag);
  }
}

/// Post-event action callback
void Geant4ParticleHandler::endEvent(const G4Event* event)  {
  int count = 0;
  int level = outputLevel();
  do {
    m_tracks->check("before recombination");
    if ( level <= VERBOSE ) dumpMap("Particle  ");
    debug("+++ Iteration:%d Track records in the array:%d",++count,m_tracks->size());
  } while( recombineParents() > 0 );

  if ( level <= VERBOSE ) dumpMap(  "Recombined");
  // Rebase the simulated tracks, so that they fit to the generator particles
  rebaseSimulatedTracks(0);
  if ( level <= VERBOSE ) dumpMap(  "Rebased   ");
  // Consistency check....
  checkConsistency();
  /// Call the user particle handler
  if ( m_userHandler )  {
    m_userHandler->end(event);
  }
  setVertexEndpointBit();

  // Now export the data to the final record.
  Geant4ParticleMap* part_map = context()->event().extension<Geant4ParticleMap>();
  part_map->adopt(m_particleMap, m_equivalentIDs, m_equivalentOthers);
  m_primaryMap = 0;
  clear();
}

/// Fill the list of the tracks with a stored particle
void Geant4ParticleHandler::collectStoredTracks()   {
  m_storedTracks.clear();
  m_tracks->forEach([this](int g4_id, Particle* p, int) { if ( p ) m_storedTracks.push_back(g4_id); });
}

/// Identifier of the equivalent MCParticle of a track after rebaseSimulatedTracks or NO_EQUIVALENT
int Geant4ParticleHandler::equivalentParticle(int g4_id)  const   {
  if ( g4_id >= 0 && std::size_t(g4_id) < m_equivalentIDs.size() ) return m_equivalentIDs[g4_id];
  auto i = m_equivalentOthers.find(g4_id);
  return i == m_equivalentOthers.end() ? Geant4ParticleMap::NO_EQUIVALENT : (*i).second;
}

/// Rebase the simulated tracks, so that they fit to the generator particles
void Geant4ParticleHandler::rebaseSimulatedTracks(int )   {
  /// No we have to update the map of equivalent tracks and assign the 'equivalentTrack' entry
  constexpr int    none = Geant4ParticleMap::NO_EQUIVALENT;
  ParticleMap      finalParticles;
  ParticleMap::const_iterator ipar, iend, i;
  int count;

  Geant4PrimaryInteraction* interaction = context()->event().extension<Geant4PrimaryInteraction>();
  ParticleMap& pm = interaction->particles;
  collectStoredTracks();
  m_equivalentIDs.assign(m_tracks->size(), none);
  m_equivalentOthers.clear();

  // (1.0) Copy the pre-defined particle mapping for the simulated tracks
  //       It is assumed the mapping is ZERO based without holes.
  for(count = 0, iend=pm.end(), i=pm.begin(); i!=iend; ++i)  {
    Particle* p = (*i).second;
    finalParticles[p->id] = p;
    if ( p->id > count ) count = p->id;
    if ( (p->reason&G4PARTICLE_PRIMARY) != G4PARTICLE_PRIMARY )  {
      p->addRef();
    }
  }
  // (1.1) Define the new particle mapping for the simulated tracks
  ++count;
  for( int g4_id : m_storedTracks )  {
    Particle* p = m_tracks->particle(g4_id);
    if ( (p->reason&G4PARTICLE_PRIMARY) != G4PARTICLE_PRIMARY )  {
      finalParticles[count] = p;
      p->id = count;
      ++count;
    }
  }
  // (2) Re-evaluate the corresponding geant4 track equivalents using the new mapping.
  //     An ancestor has a smaller identifier than its descendants. In ascending order its
  //     equivalent particle is therefore already known when it is needed.
  auto wrong_type = [](int code)  {
    int pdg = int(std::abs(code)+0.1);
    return pdg != 0 && pdg<36 && !(pdg > 10 && pdg < 17) && pdg != 22;
  };
  // Particles which failed the test of the type, by identifier. Bit 0 and 1: error in test 1 and 2
  std::map<int,int> wrong_particles;
  auto check_type = [&](Particle* p)  {
    const G4ParticleDefinition* def = Geant4ParticleHandle(p).definition();
    const int flags = (def && wrong_type(def->GetPDGEncoding()) ? 1 : 0) | (wrong_type(p->pdgID) ? 2 : 0);
    if ( flags ) wrong_particles[p->id] = flags;
  };
  auto set_equivalent = [this](int track, int id)  {
    if ( track >= 0 && track < int(m_equivalentIDs.size()) ) m_equivalentIDs[track] = id;
    else if ( id != none ) m_equivalentOthers[track] = id;
    else m_equivalentOthers.erase(track);
  };
  // Tracks with a particle, but not seen at the end of tracking: known to descendants, but not exported
  std::vector<int> not_ended;
  m_tracks->forEach([&](int track, Particle* p, int ancestor)  {
    int id = none, g4_equiv = track;
    if ( p )  {
      id = p->id;
      check_type(p);
      if ( ancestor == none )  {
        set_equivalent(track, id);
        not_ended.push_back(track);
        return;
      }
    }
    else if ( ancestor == none )  {
      return;
    }
    else if ( ancestor < track )  {
      id = equivalentParticle(ancestor);
    }
    else  {
      while( !(p=m_tracks->particle(g4_equiv)) )  {
        const int next = m_tracks->ancestor(g4_equiv);
        if ( next == none ) break;  // ERROR !! Will be handled by printout below
        g4_equiv = next;
      }
      if ( p )  {
        id = p->id;
        check_type(p);
      }
    }
    set_equivalent(track, id);  // requires (1) to be filled properly!
    if ( id != none && wrong_particles.empty() ) return;
    const auto wrong = wrong_particles.find(id);
    if ( id != none && wrong == wrong_particles.end() ) return;
    // Error: follow the chain for the message
    for( g4_equiv = track; !m_tracks->particle(g4_equiv); )  {
      const int next = m_tracks->ancestor(g4_equiv);
      if ( next == none ) break;
      g4_equiv = next;
    }
    if ( id == none )
      error("+++ No Equivalent particle for track:%d last known is:%d",ancestor,g4_equiv);
    else  {
      if ( (*wrong).second&1 )
        error("+++ ERROR: Geant4 particle for track:%d last known is:%d -- is gluon or quark!",ancestor,g4_equiv);
      if ( (*wrong).second&2 )
        error("+++ ERROR(2): Geant4 particle for track:%d last known is:%d -- is gluon or quark!",ancestor,g4_equiv);
    }
  });
  for( int track : not_ended )
    set_equivalent(track, none);

  m_tracks->check("before rebase");
  m_tracks->check(*this);

  // (3) Compute the particle's parents and daughters.
  //     Replace the original Geant4 track with the
  //     equivalent particle still present in the record.
  // Note:
  //     We rely here on the ordering of the particles accoding to their
  //     Processing by Geant4 to establish mother daughter relationships.
  //     == > use finalParticles map and NOT m_particleMap.
  int equiv_id = -1;
  for( auto& part : finalParticles )  {
    auto& p = part.second;
    if ( p->g4Parent > 0 )  {
      equiv_id = equivalentParticle(p->g4Parent);
      if ( equiv_id != none )  {
        if ( (ipar=finalParticles.find(equiv_id)) != finalParticles.end() )  {
          Particle* q = (*ipar).second;
          bool      prim = (p->reason&G4PARTICLE_PRIMARY) == G4PARTICLE_PRIMARY;
          // We assume that the mother daughter relationship
          // is filled by the event readers!
          if ( !prim )  {
            p->parents.insert(q->id);
          }
          if ( !p->parents.empty() )  {
            int parent_id = (*p->parents.begin());
            if ( parent_id == q->id )
              q->daughters.insert(p->id);
            else if ( !prim )
              error("+++ Inconsistency in equivalent record! Parent: %d Daughter:%d",q->id, p->id);
          }
          else   {
            error("+++ Inconsistency in parent relashionship: %d NO parent!", p->id);
          }
          continue;
        }
      }
      error("+++ Inconsistency in particle record: Geant4 parent %d "
            "of particle %d not in record of final particles!",
            p->g4Parent,p->id);
    }
  }
#if 0
  for(iend=finalParticles.end(), i=finalParticles.begin(); i!=iend; ++i)  {
    Particle* p = (*i).second;
    if ( p->g4Parent > 0 )  {
      int parent_id = (*p->parents.begin());
      if ( (ipar=finalParticles.find(parent_id)) != finalParticles.end() )  {
        Particle* q = (*ipar).second;
        // Generator particles have a proper history.
        // We only deal with particles, which are not of MC origin.
        //p->parents.insert(q->id);
        if ( parent_id == q->id )
          q->daughters.insert(p->id);
        else
          error("+++ Inconsistency in equivalent record! Parent: %d Daughter:%d",q->id, p->id);
        continue;
      }
      error("+++ Inconsistency in particle record: Geant4 parent %d "
            "of particle %d not in record of final particles!",
            p->g4Parent,p->id);
    }
  }
#endif
  // The map has taken over the references of the stored particles
  m_tracks->clear();
  m_storedTracks.clear();
  m_particleMap = std::move(finalParticles);
}

/// Default callback to be answered if the particle should be kept if NO user handler is installed
bool Geant4ParticleHandler::defaultKeepParticle(Particle& particle)   {
  PropertyMask mask(particle.reason);
  bool secondaries    =  mask.isSet(G4PARTICLE_HAS_SECONDARIES);
  bool tracker_track  =  mask.isSet(G4PARTICLE_CREATED_TRACKER_HIT);
  bool calo_track     =  mask.isSet(G4PARTICLE_CREATED_CALORIMETER_HIT);
  bool hits_produced  =  mask.isSet(G4PARTICLE_CREATED_HIT);
  bool low_energy     = !mask.isSet(G4PARTICLE_ABOVE_ENERGY_THRESHOLD);

  /// Remove this track if it has not created a hit and the energy is below threshold
  if ( mask.isNull() || (secondaries && low_energy && !hits_produced) )  {
    return true;
  }
  /// Remove this track if the energy is below threshold. Reassign hits to parent.
  else if ( !hits_produced && low_energy )  {
    return true;
  }
  /// Remove this track if the origine is in the calorimeter. Reassign hits to parent.
  else if ( !tracker_track && calo_track && low_energy )  {
    return true;
  }
  else  {
    //printout(INFO,name(),"+++ Track: %d should be kept for no obvious reason....",id);
  }
  return false;
}

/// Clean the monte carlo record. Remove all unwanted stuff.
/// This is the core of the object executed at the end of each event action.
int Geant4ParticleHandler::recombineParents()  {
  // Tracks to be removed, in descending order
  std::vector<int> remove;
  collectStoredTracks();

  /// Need to start from BACK, to clean first the latest produced stuff.
  for( auto i = m_storedTracks.rbegin(); i != m_storedTracks.rend(); ++i )  {
    const int g4_id = *i;
    Particle* p = m_tracks->particle(g4_id);
    PropertyMask mask(p->reason);
    // Allow the user to force the particle handling either by
    // or the reason mask with G4PARTICLE_KEEP_USER or
    // to set the reason mask to NULL in order to drop it.
    //
    // If the mask entry is set to G4PARTICLE_FORCE_KILL
    // or is set to NULL, the particle is ALWAYS removed
    //
    // Note: This may override all other decisions!
    bool remove_me = m_userHandler ? m_userHandler->keepParticle(*p) : defaultKeepParticle(*p);

    // Now look at the property mask of the particle
    if ( mask.isNull() || mask.isSet(G4PARTICLE_FORCE_KILL) )  {
      remove_me = true;
    }
    else if ( mask.isSet(G4PARTICLE_KEEP_USER) )  {
      /// If user decides it must be kept, it MUST be kept!
      mask.set(G4PARTICLE_KEEP_USER);
      continue;
    }
    else if ( mask.isSet(G4PARTICLE_PRIMARY) )   {
      /// Primary particles MUST be kept!
      continue;
    }
    else if ( mask.isSet(G4PARTICLE_KEEP_ALWAYS) )   {
      continue;
    }
    else if ( mask.isSet(G4PARTICLE_KEEP_PARENT) )  {
      //continue;
    }
    else if ( mask.isSet(G4PARTICLE_KEEP_PROCESS) )  {
      if( Particle* parent_part = m_tracks->particle(p->g4Parent) )   {
        PropertyMask parent_mask(parent_part->reason);
        if ( parent_mask.isSet(G4PARTICLE_ABOVE_ENERGY_THRESHOLD) )   {
          parent_mask.set(G4PARTICLE_KEEP_PARENT);
          continue;
        }
      }
      // Low energy stuff. Remove it. Reassign to parent.
      //remove_me = true;
    }

    /// Remove this track from the list and also do the cleanup in the parent's children list
    if ( remove_me )  {
      remove.push_back(g4_id);
      m_tracks->setAncestor(g4_id, p->g4Parent);
      if( Particle* parent_part = m_tracks->particle(p->g4Parent) )   {
        PropertyMask(parent_part->reason).set(mask.value());
        parent_part->steps += p->steps;
        parent_part->secondaries += p->secondaries;
        /// Update of the particle using the user handler
        if ( m_userHandler )  {
          m_userHandler->combine(*p, *parent_part);
        }
      }
    }
  }
  for( auto r = remove.rbegin(); r != remove.rend(); ++r )  {
    m_tracks->particle(*r)->release();
    m_tracks->setParticle(*r, nullptr);
  }
  return int(remove.size());
}

/// Check the record consistency
void Geant4ParticleHandler::checkConsistency()  const   {
  int num_errors = 0;

  /// First check the consistency of the particle map itself
  for(const auto& part : m_particleMap )  {
    Geant4Particle* particle = part.second;
    Geant4ParticleHandle p(particle);
    PropertyMask mask(p->reason);
    PropertyMask status(p->status);
    std::set<int>& daughters = p->daughters;
    ParticleMap::const_iterator j;
    // For all particles, the set of daughters must be contained in the record.
    for( int id_dau : daughters )   {
      if ( j=m_particleMap.find(id_dau); j == m_particleMap.end() )   {
        ++num_errors;
        error("+++ Particle:%d Daughter %d is not in particle map!",p->id,id_dau);
      }
    }
    // We assume that particles from the generator have consistent parents
    // For all other particles except the primaries, the parent must be contained in the record.
    if ( !mask.isSet(G4PARTICLE_PRIMARY) && !status.anySet(G4PARTICLE_GEN_STATUS) )  {
      bool in_map = false, in_parent_list = false;
      int  parent_id = -1;
      if( int equiv = equivalentParticle(p->g4Parent); equiv != Geant4ParticleMap::NO_EQUIVALENT )   {
        parent_id = equiv;
        in_map    = (j=m_particleMap.find(parent_id)) != m_particleMap.end();
        in_parent_list = p->parents.find(parent_id) != p->parents.end();
      }
      if ( !in_map || !in_parent_list )  {
        char parent_list[1024];
        parent_list[0] = 0;
        ++num_errors;
        p.dumpWithMomentum(ERROR,name(),"INCONSISTENCY");
        for( int ip : p->parents )
          ::snprintf(parent_list+strlen(parent_list),sizeof(parent_list)-strlen(parent_list),"%d ",ip);
        error("+++ Particle:%d Parent %d (G4id:%d)  In record:%s In parent list:%s [%s]",
              p->id,parent_id,p->g4Parent,yes_no(in_map),yes_no(in_parent_list),parent_list);
      }
    }
  }

  if ( num_errors > 0 )  {
    except("+++ Consistency check failed. Found %d problems.",num_errors);
  }
}

void Geant4ParticleHandler::setVertexEndpointBit() {
  for( auto& part : m_particleMap )   {
    auto* p = part.second;
    if( !p->parents.empty() ) {
      PropertyMask mask(p->status);
      //if the particle did not go to geant4 none of these flags is set
      // we shouldn't set the vertex bit in this case.
      if(not mask.anySet(G4PARTICLE_SIM_CREATED
                         |G4PARTICLE_SIM_BACKSCATTER
                         |G4PARTICLE_SIM_DECAY_TRACKER
                         |G4PARTICLE_SIM_DECAY_CALO
                         |G4PARTICLE_SIM_LEFT_DETECTOR
                         |G4PARTICLE_SIM_STOPPED)) {
        continue;
      }
      Geant4Particle *parent(m_particleMap[ *p->parents.begin() ]);
      const double X( parent->vex - p->vsx );
      const double Y( parent->vey - p->vsy );
      const double Z( parent->vez - p->vsz );
      if( sqrt(X*X + Y*Y + Z*Z) > m_minDistToParentVertex ){
        mask.set(G4PARTICLE_SIM_PARENT_RADIATED);
      }
    }
  }
}
