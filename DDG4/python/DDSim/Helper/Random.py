"""Helper object for random number generator objects"""

from DDSim.Helper.ConfigHelper import ConfigHelper
import random
import logging

logger = logging.getLogger(__name__)


class Random (ConfigHelper):
  """Properties for the random number generator"""

  def __init__(self):
    super(Random, self).__init__()
    self.seed = None
    self.type = None
    self.luxury = 1
    self.replace_gRandom = True
    self.file = None
    self._random = None

    self._enableEventSeed_EXTRA = {'help': "If True, calculate random seed for each event based"
                                           "on eventID and runID\nAllows reproducibility even when"
                                           "SkippingEvents"}
    self.enableEventSeed = False
    self._closeProperties()

  def initialize(self, DDG4, kernel, output):
    """ initialize the random generator

    :param DDG4: DDG4 module
    :param kernel: Geant4 kernel
    :param int output: output level
    :returns: Geant4Random instance
    """
    if self._random:
      return self._random
    self._random = DDG4.Action(kernel, 'Geant4Random/R1')

    if self.seed is None:
      # System provided random source, truely random according to documentation
      self.seed = random.SystemRandom().randint(0, 2**31 - 1)
      logger.info("Choosing random seed for you: %s", self.seed)

    self._random.Seed = self.seed
    self._random.Luxury = self.luxury

    if self.type is not None:
      self._random.Type = self.type

    self._random.initialize()

    # Needs to be called after initilisation
    if output <= 3:
      self._random.showStatus()
    return self._random

  def addEventSeed(self, DDG4, kernel, readers, others):
    """ order the generator actions of one kernel around the per-event reseeding

    The event seed is a hash of the run seed, the run ID and the event ID. The input readers
    set the event ID (in multi-threaded mode it is the index of the event in the input file,
    not the ID Geant4 handed to the worker), so they run first. Every other generator action
    (vertex smearing, boosts, guns, user plugins) may draw random numbers and runs after the
    reseeding. Without event seeding the order is left as it was.

    :param DDG4: DDG4 module
    :param kernel: Geant4 kernel of the calling thread (the worker kernel in multi-threaded mode)
    :param readers: input reader actions
    :param others: all other generator actions, in their original order
    :returns: list of generator actions in the order they must run
    """
    if not self.enableEventSeed:
      return None
    seeder = DDG4.GeneratorAction(kernel, 'Geant4EventSeed/EventSeeder1')
    seeder.InitialSeed = int(self.seed)
    return list(readers) + [seeder] + list(others)
