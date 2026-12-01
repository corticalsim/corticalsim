#ifndef TYPES_HPP
#define TYPES_HPP

/*******************************************************************************************************************************************************/
// For details of simulation implementation:
// Chakrabortty B, Blilou I, Scheres B, Mulder BM (2018) A computational
// framework for cortical microtubule dynamics in realistically shaped plant
// cells. PLoS Comput Biol 14(2): e1005959.
// https://doi.org/10.1371/journal.pcbi.1005959

/***********************************************************************************************/
// This is a framework to simulate cortical microtubule dynamics in arbitrary
// Shaped plant cells. The program is developed by Bandan Chakrabortty
// (07/03/2013) and some basic implementations are used from (cortSim:1.20)
// developed by Simon Tindemans (01/04/2008)

/*********************************************************************************************/
/*
 * IMPORTANT: pitfalls to watch out for when extending the code
 * * The microtubule is only assumed to grow in length at the plus end. This is
 * not an MTTip property, but a property of the Microtubule functions.
 * Two-sided growth can be enabled, but needs plus/minus distinctions for the
 * events. Also, tips with velocity zero (usually non-treadmilling minus ends)
 * are assumed to be in a 'shrinking' state.
 * * The program assumes a stable sort order for the intersection lists. This
 * is true in practice (in all common implementations), but not mandated by the
 * standard.
 * * If the tubulin pool size is decreased on the fly, care should be taken
 * that the actual density doesn't exceed the pool size. In this situation, the
 * behaviour is undefined.
 * * In microtubule.cpp and system.cpp, compiler warnings are (should be)
 * issued for using the 'this' pointer within the initializer list, because the
 * 'this' pointer cannot be used until the initialization has completed. The
 *   current use is ok, because the pointer is only used to store the address
 * of the parent object. NOTE: when making changes to the code, take care NOT
 * to use this pointer within the constructors of other objects!
 */

#include <cstdint>
#define PROGRAM_VERSION "BC.2018"
#define CROSS_SEV
#include <vector>
#include <list>
#include <map>
#include <queue>
#include <string>
#include <cstring>
#include <cmath>
#include <iomanip>
#include <fstream>
#include <float.h>
#include <sys/stat.h>
#include <cstddef>
#include "randhub.hpp"
#include "DLList.hpp"
#include "CompactList.hpp"

class System;
class Microtubule;
class Segment;
class MTTip;
class DeterministicEvent;
class Parameters;
class Geometry;
class Region;
class Trajectory;
class TrajectoryVector;
class Intersection;

#ifdef CROSS_SEV
class OccupiedIntersection;
#endif

using IntersectionItr = std::multimap<double, Intersection>::iterator;
using EventDescriptorIndex = int;
using EventTrackingTag = int;
using TrjSegmentTag = std::list<Segment*>::iterator;
using TrjMTTipTag = std::list<MTTip*>::iterator;
using RegionMTTipTag = std::list<MTTip*>::iterator;

// new data type definition
enum class Direction : std::int8_t
{
    FORWARD = 1,
    BACKWARD = -1,
};

extern std::string direction_type_text[];

enum class DeterministicEventType : std::uint8_t
{
    NONE = 0,
    WALL,
    COLLISION,
    BACKTRACK,
    END_OF_SEGMENT,
    DISAPPEAR,
};

enum class GlobalEventType : std::uint8_t
{
    MEASURE = 1,
    SNAPSHOT,
    STOP,
    STATUS,
    PARAMETER_CHANGE,
    SIGNAL_PPB,
};

enum class StochasticEventType : std::uint8_t
{
    CATASTROPHE = 1,
    RESCUE,
    KATANIN,
    SEVERING_AT_CROSS,
    NUCLEATION,
};

enum class CollisionType : std::uint8_t
{
    ZIPPER = 1,
    CROSSOVER,
    INDUCED_CATASTROPHE,
};

enum class NucleationType : std::uint8_t
{
    ISOTROPIC = 0,
    COUNT_LAST,
};

extern std::string nucleation_type_text[];

enum class InteractionType : std::uint8_t
{
    ZIP_FIRST = 0,
    CAT_FIRST,
    COUNT_LAST,
};

extern std::string interaction_type_text[];

enum class BundleType : std::uint8_t
{
    SIMPLE = 0,
    STICKY,
    NO_ZIP,
    MULTI_COLLISION,
    NCOLLISION,
    COUNT_LAST,
};

extern std::string bundle_type_text[];

enum class TipType : std::uint8_t
{
    MINUS = 0,
    PLUS,
};

enum class MTType : std::uint8_t
{
    GROWING = 0,
    SHRINKING,
};

#endif // TYPES_HPP
