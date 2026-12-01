#include "trajectory.hpp"
#include "region.hpp"
#include "microtubule.hpp"
#include "segment.hpp"
#include "system.hpp"

Trajectory::Trajectory(SurfaceVector base_vec, std::vector<PointAtEdge> end_p, double l):
    base(base_vec),
    length(l),
    prev_tr(0, Direction::FORWARD, nullptr),
    next_tr(0, Direction::FORWARD, nullptr),
    prev_tr_cos_angle(1.0),
    next_tr_cos_angle(1.0)
{
#ifdef DBG_GEOMETRY
    cout << "DBG/GEOMETRY: Trajectory created\n";
#endif

    // assign end points of the trajectory
    for (int i = 0; i < 2; i++)
    {
        end_point.push_back(end_p[i]);
    }

    // increase total number of trajectories in the geometry
    base.region->geometry->system->count_trajectories++;

    // initialize the intersection list of the trajectory
    intersections.insert(std::pair<double, Intersection>(-1.0, Intersection()));

    return;
}

Trajectory::~Trajectory()
{
    // decrease total number of trajectories in the geometry
    base.region->geometry->system->count_trajectories--;
    return;
}

bool Trajectory::integrity_check()
{
    bool valid(true);

    if (prev_tr.trajectory != nullptr)
    {
        if (prev_tr.dir == Direction::BACKWARD)
        {
            if (prev_tr.trajectory->next_tr.trajectory != this)
            {
                valid = false;
                std::cout << "Integrity: trajectory dependency chain broken.\n";
            }
        }
        else
        {
            if (prev_tr.trajectory->prev_tr.trajectory != this)
            {
                valid = false;
                std::cout << "Integrity: trajectory dependency chain broken.\n";
            }
        }
    }
    if (next_tr.trajectory != nullptr)
    {
        if (next_tr.dir == Direction::FORWARD)
        {
            if (next_tr.trajectory->prev_tr.trajectory != this)
            {
                valid = false;
                std::cout << "Integrity: trajectory dependency chain broken.\n";
            }
        }
        else
        {
            if (next_tr.trajectory->next_tr.trajectory != this)
            {
                valid = false;
                std::cout << "Integrity: trajectory dependency chain broken.\n";
            }
        }
    }

    IntersectionItr is(wall_begin());

    for (size_t is_count = 1; is_count < intersections.size(); is_count++)
    {
        is++;
        if (is->second.mirror->second.mirror != is)
        {
            std::cout << "Integrity: intersection mirroring broken.\n";
            valid = false;
        }
    }

    std::list<Segment*>::iterator seg_itr(segments.begin());

    while (seg_itr != segments.end())
    {
        is = (**seg_itr).start_itr;
        if ((**seg_itr).dir == Direction::FORWARD)
        {
            while (++is != (**seg_itr).end_itr)
            {
                is->second.occupancy--;
            }
        }
        else
        {
            while (--is != (**seg_itr).end_itr)
            {
                is->second.occupancy--;
            }
        }
        seg_itr++;
    }
    // now, check whether all occupancy counts are zero
    is = intersections.begin();
    while (++is != intersections.end())
    {
        if (is->second.occupancy != 0)
        {
            std::cerr << "Detected occupancy " << is->second.occupancy << " (should be zero).\n";
            valid = false;
        }
    }

    seg_itr = segments.begin();
    while (seg_itr != segments.end())
    {
        is = (**seg_itr).start_itr;
        if ((**seg_itr).dir == Direction::FORWARD)
        {
            while (++is != (**seg_itr).end_itr)
            {
                is->second.occupancy++;
            }
        }
        else
        {
            while (--is != (**seg_itr).end_itr)
            {
                is->second.occupancy++;
            }
        }
        seg_itr++;
    }

    if (!valid)
    {
        std::cerr << "Invalid occupancy count found during integrity check.\n";
    }

    return valid;
}

double Trajectory::segment_length()
{
    double sum_length(0.0);
    std::list<Segment*>::iterator seg(segments.begin());

    // calculate total length of all the segments present in the trajectory
    while (seg != segments.end())
    {
        sum_length += (**seg).length();
        seg++;
    }
    return sum_length;
}

double Trajectory::covered_length()
{
    std::list<Segment*>::iterator seg(segments.begin());
    std::list<double> start_points;
    std::list<double> end_points;

    // store the start and end point locations of segments in two seperate list
    while (seg != segments.end())
    {
        start_points.push_back(std::min((**seg).start, (**seg).end));
        end_points.push_back(std::max((**seg).start, (**seg).end));
        seg++;
    }

    // make sure the last value of start-point-list is maximum of all values from both lists
    start_points.push_back(VERY_LARGE);

    // sort the distances
    start_points.sort();
    end_points.sort();

    double previous_pos(0.0);
    double current_pos(0.0);
    int occupancy(0);
    double c_length(0.0);
    std::list<double>::iterator stepup(start_points.begin());
    std::list<double>::iterator stepdown(end_points.begin());

    while (stepdown != end_points.end())
    {
        current_pos = std::min(*stepup, *stepdown);

        // sum up only once and if the trajectory is covered, i.e. avoid multiple addition for bundles
        if (occupancy >= 1)
        {
            c_length += current_pos - previous_pos;
        }

        previous_pos = current_pos;

        // occupancy increasing, chances of the presence of bundle increasing
        if ((*stepup) < (*stepdown))
        {
            stepup++;
            occupancy++;
        }

        // occupancy decreasing, chances of the presence of bundle decresing
        else
        {
            stepdown++;
            occupancy--;
        }
    }

    return c_length;
}

void Trajectory::invalidate_intersection(IntersectionItr& old_is)
{
    std::list<MTTip*>::iterator tip(notification_list.begin());

    // notify all tips on the current trajectory that a previous insertion is invalidated
    while (tip != notification_list.end())
    {
        (**tip).notify_remove(old_is);
        tip++;
    }

    return;
}

void Trajectory::new_intersection(IntersectionItr& new_is)
{
#ifdef DBG_GEOMETRY
    cout << "DBG/GEOMETRY: Trajectory::newIntersection() called.\n";
#endif

    std::list<Segment*>::iterator seg(segments.begin());

    int occupancy(0);

    // find whether the new intersection is a cross-intersection for the segment
    while (seg != segments.end())
    {
        (**seg).mt->update_length();

        if ((**seg).crosses_intersection(new_is))
        {
            occupancy++;
        }

        seg++;
    }

    // assign complemetary occupancy for the new intersection
    new_is->second.occupancy = occupancy;

    // notify all tips on the current trajectory that a new insertion has happened
    std::list<MTTip*>::iterator tip(notification_list.begin());
    while (tip != notification_list.end())
    {
        (**tip).notify_insert(new_is);
        tip++;
    }

    return;
}

int Trajectory::difference_sign(IntersectionItr itr1, double pos1, IntersectionItr itr2, double pos2)
{
    // returns the sign of 'pos1 - pos2'. If the two positions are equal, the iterators are used instead to determine
    // order.
    if (pos1 - pos2 > ZERO_CUTOFF)
    {
        return 1;
    }

    else if (pos1 - pos2 < -ZERO_CUTOFF)
    {
        return -1;
    }

    else
    {
        if (itr1 == itr2)
        {
            return 0;
        }
        if (itr1 == wall_end())
        {
            return 1;
        }

        do
        {
            itr2++;
        } while ((itr2 != wall_end()) && (itr1 != itr2));

        if (itr1 == itr2)
        {
            return 1;
        }
        else
        {
            return -1;
        }
    }
}

TrjSegmentTag Trajectory::insert_segment(Segment* s)
{
#ifdef DBG_ASSERT
    // check whether the size of the inserted segment equals zero, for insertion of non-zero segments, take care to
    // update the occupancy numbers
    if (std::abs(s->end - s->start) > ZERO_CUTOFF)
    {
        cerr << "DBG/ASSERT: ERROR: Not permitted to insert segment with non-zero length.\n";
        exit(-1);
    }
#endif

    // insert a new segment to the trajectory
    return segments.insert(segments.end(), s);
}

void Trajectory::remove_segment(TrjSegmentTag s)
{
#ifdef DBG_GEOMETRY
    cout << "DBG/GEOMETRY: Trajectory::removeSegment() called.\n";
#endif

    // remove segment
    segments.erase(s);

    // if the associated trajectory has no segement and no tips, then remove the whole trajectory
    conditional_remove();

    return;
}

TrjMTTipTag Trajectory::register_for_notifications(MTTip* p_tip)
{
    // a new tip arrived on the trajectory, add it to the notification list
    return notification_list.insert(notification_list.end(), p_tip);
}

void Trajectory::unregister_for_notifications(TrjMTTipTag tag)
{
    // a tip is leaving the trajectory, remove it from the notification list
    notification_list.erase(tag);

    // if the associated trajectory has no tips and no segments, then remove the whole trajectory
    conditional_remove();
    return;
}

TrajectoryVector Trajectory::next_trajectory(Direction dir)
{
    if (dir == Direction::FORWARD)
    {
        // direction forward and a next trajectory is waiting to take the tip on board
        if (next_tr.trajectory != nullptr)
        {
#ifdef DBG_GEOMETRY
            cout << "DBG/GEOMETRY: Following existing trajectory link forward. [from "
                 << RegionTypeText[base.region->type] << " to " << RegionTypeText[nextTr.trajectory->base.region->type]
                 << "]\n";
#endif

            return next_tr;
        }
    }

    else
    {
        // direction backward and a previous trajectory is waiting to take the on board
        if (prev_tr.trajectory != nullptr)
        {
#ifdef DBG_GEOMETRY
            cout << "DBG/GEOMETRY: Following existing trajectory link forward. [from "
                 << RegionTypeText[base.region->type] << " to " << RegionTypeText[prevTr.trajectory->base.region->type]
                 << "]\n";
#endif

            return prev_tr;
        }
    }

    // there is no next/previous trajectory to take the tip, so extend (create a new) trajectory
    return base.region->geometry->extend_trajectory(this, dir);
}

void Trajectory::conditional_remove()
{
    // if there is no segments and no tips, associted with a trajectory, then remove it rigth way
    if (segments.empty() && (notification_list.size() == 0))
    {
        base.region->remove_trajectory(this);
    }

    return;
}
