// Contract of ERF::is_it_time_for_action, which decides at the end of a step whether an output
// written every so many steps (action_interval) or every so much simulated time (action_per) is
// due. The line, plane and station samplers, the boundary planes and the logs of integrated
// quantities all ask it. With a start time it answers no before that time, and from then on
// what it answers without one: the start time removes the earlier outputs and leaves the later
// ones on the steps they had. The CTest SamplerStartTime checks the same on the files the three
// samplers write, and ABL_BndryPlanes_StartTime on the boundary planes.

#include <vector>

#include <gtest/gtest.h>

#include <ERF.H>

namespace {

using Steps = std::vector<int>;

// The steps 1 to nsteps of a run with a fixed time step at whose end the action is taken
Steps action_steps (int nsteps, double dt, int interval, double per, double start_time)
{
    Steps steps;
    for (int step = 1; step <= nsteps; ++step) {
        if (ERF::is_it_time_for_action(step, step * dt, dt, interval, per, start_time)) {
            steps.push_back(step);
        }
    }
    return steps;
}

} // namespace

TEST(IsItTimeForAction, NoStartTimeIsAStartTimeOfZero)
{
    // the five arguments of the callers that have no start time, step 0 included
    for (int step = 0; step <= 12; ++step) {
        const double time = 0.5 * step;
        EXPECT_EQ(ERF::is_it_time_for_action(step, time, 0.5, 3, -1.0), step % 3 == 0) << "step " << step;
        EXPECT_EQ(ERF::is_it_time_for_action(step, time, 0.5, 3, -1.0, 0.0), step % 3 == 0) << "step " << step;
    }
}

TEST(IsItTimeForAction, StartTimeRemovesTheEarlierActionsAndDoesNotShiftTheLaterOnes)
{
    // every 3 steps of 0.5 s: at 1.5, 3, 4.5 and 6 s
    EXPECT_EQ(action_steps(12, 0.5, 3, -1.0, 0.0), (Steps{3, 6, 9, 12}));
    // from 2 s on the first is step 6, where it was, not step 4 (2 s) or step 7 (three steps on)
    EXPECT_EQ(action_steps(12, 0.5, 3, -1.0, 2.0), (Steps{6, 9, 12}));
}

TEST(IsItTimeForAction, ActionAtTheStartTimeItselfIsTaken)
{
    // step 6 ends at 3 s
    EXPECT_EQ(action_steps(12, 0.5, 3, -1.0, 3.0), (Steps{6, 9, 12}));
    EXPECT_EQ(action_steps(12, 0.5, 3, -1.0, 3.25), (Steps{9, 12}));
}

TEST(IsItTimeForAction, StartTimeHoldsForAnIntervalInTime)
{
    // every 1.5 s with steps of 0.5 s: at 1.5, 3, 4.5 and 6 s
    EXPECT_EQ(action_steps(12, 0.5, -1, 1.5, 0.0), (Steps{3, 6, 9, 12}));
    EXPECT_EQ(action_steps(12, 0.5, -1, 1.5, 2.0), (Steps{6, 9, 12}));
    EXPECT_EQ(action_steps(12, 0.5, -1, 1.5, 3.0), (Steps{6, 9, 12}));
}

TEST(IsItTimeForAction, StartTimeAfterTheLastStepTakesNoAction)
{
    EXPECT_TRUE(action_steps(12, 0.5, 3, 1.5, 100.0).empty());
}

TEST(IsItTimeForAction, StartTimeDoesNotTurnAnActionOn)
{
    // no interval in steps or in time: nothing is due, before or after a start time
    EXPECT_TRUE(action_steps(12, 0.5, -1, -1.0, 0.0).empty());
    EXPECT_TRUE(action_steps(12, 0.5, -1, -1.0, 2.0).empty());
}

TEST(IsItTimeForAction, StepEndingJustShortOfTheStartTimeByRoundOffIsTaken)
{
    // The time is the sum of the steps: ten steps of 0.1 end at 0.9999999999999999, not 1
    double time = 0.0;
    for (int step = 1; step <= 10; ++step) { time += 0.1; }
    ASSERT_LT(time, 1.0);
    EXPECT_TRUE(ERF::is_it_time_for_action(10, time, 0.1, 10, -1.0, 1.0));
    // A start time a real fraction of a step later still waits for the next action
    EXPECT_FALSE(ERF::is_it_time_for_action(10, time, 0.1, 10, -1.0, 1.05));
}
