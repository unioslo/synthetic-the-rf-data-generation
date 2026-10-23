function tests = test_temporal_motion
% Regression tests for motion accumulation, independent of simulation toolboxes.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.TestData.originalPath = path;
repoRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repoRoot, 'utils'));
end

function teardownOnce(testCase)
path(testCase.TestData.originalPath);
end

function testConstantVelocityIntervals(testCase)
times = (0:8) * 0.1;
velocity = [1, -2, 3; 4, 0, -6];
data = repmat(velocity, 1, 1, numel(times));
intervals = [0, 0.8; 0.1, 0.4; 0.07, 0.36; 0.12, 0.18; ...
    0.1, 0.1; 0.15, 0.15; 0.8, 0.8];

for row = 1:size(intervals, 1)
    t0 = intervals(row, 1);
    t1 = intervals(row, 2);
    actual = get_inter_trans_disp(data, times, t0, t1, 'velocity');
    verifyEqual(testCase, actual, velocity * (t1-t0), 'AbsTol', 2e-14);
end

% Omitting the motion type must retain the velocity default.
actual = get_inter_trans_disp(data, times, 0.12, 0.18);
verifyEqual(testCase, actual, velocity * 0.06, 'AbsTol', 2e-14);
end

function testLinearVelocityWithShiftedTimeOrigin(testCase)
origin = 2.5;
times = origin + (0:10) * 0.07;
offset = [1, -2, 0; 4, 3, -6];
slope = [0.5, 2, -1; -3, 0, 4];
data = linearVelocity(offset, slope, times-origin);
intervals = origin + [0, 0.7; 0.07, 0.42; 0.023, 0.619; 0.151, 0.168];

for row = 1:size(intervals, 1)
    t0 = intervals(row, 1);
    t1 = intervals(row, 2);
    expected = offset * (t1-t0) + ...
        slope * ((t1-origin)^2-(t0-origin)^2) / 2;
    actual = get_inter_trans_disp(data, times, t0, t1, 'velocity');
    verifyEqual(testCase, actual, expected, 'AbsTol', 2e-13);
end
end

function testVelocityPartitionDoesNotDoubleCount(testCase)
times = (0:8) * 0.1;
data = reshape(1:6, 2, 3, 1) .* reshape(sin(5*times), 1, 1, []);
boundaries = [0.03, 0.07, 0.17, 0.201, 0.41, 0.73];
whole = get_inter_trans_disp(data, times, boundaries(1), boundaries(end), 'velocity');
parts = zeros(2, 3);
for interval = 1:numel(boundaries)-1
    parts = parts + get_inter_trans_disp(data, times, ...
        boundaries(interval), boundaries(interval+1), 'velocity');
end
verifyEqual(testCase, parts, whole, 'AbsTol', 2e-14);
end

function testUnequalIncrementsMatchInterpolatedCumulativeDisplacement(testCase)
times = 2.5 + (0:7) / 3940;
data = reshape((1:48) * 1e-6, 2, 3, []);
dt = times(2)-times(1);
intervals = [times(1), times(end); times(1)+0.1*dt, times(end)-0.6*dt; ...
    times(3)+0.1*dt, times(3)+0.8*dt; times(3), times(6); times(end), times(end)];

% A stored sample is the increment ending at its timestamp. The first
% cumulative value is the baseline and cancels when taking differences.
cumulative = reshape(permute(cumsum(data, 3), [3, 1, 2]), numel(times), []);
for row = 1:size(intervals, 1)
    t0 = intervals(row, 1);
    t1 = intervals(row, 2);
    expected = interp1(times, cumulative, t1, 'linear') - ...
        interp1(times, cumulative, t0, 'linear');
    actual = get_inter_trans_disp(data, times, t0, t1, 'displacement_increment');
    verifyEqual(testCase, actual, reshape(expected, 2, 3), 'AbsTol', 2e-15);
end
end

function test3940HzIncrementsAt3000Hz(testCase)
times = (0:49) / 3940;
data = ones(2, 3, numel(times)) * 1e-6;
[motion, pulseStarts] = sample_motion_at_prf('fem', data, times, 3000, 0);

% One micrometre per source interval is 1.313333... micrometres per pulse.
expectedIncrement = 1e-6 * 3940 / 3000;
verifySize(testCase, motion.x, [2, 37]);
verifyEqual(testCase, pulseStarts, (0:36)/3000, 'AbsTol', 2e-16);
for component = {'x', 'y', 'z'}
    actual = motion.(component{1});
    verifyEqual(testCase, actual, ones(2, 37) * expectedIncrement, 'AbsTol', 2e-18);
    verifyEqual(testCase, sum(actual, 2), ones(2, 1) * 37 * expectedIncrement, ...
        'AbsTol', 2e-17);
end
end

function testSinglePrecisionShapeAndValues(testCase)
times = (0:10) * 1e-4;
velocity = single([1, -2, 3; 4, 0, -6]);
data = repmat(velocity, 1, 1, numel(times));
t0 = 0.000035;
t1 = 0.000877;
actual = get_inter_trans_disp(data, times, t0, t1, 'velocity');
verifyClass(testCase, actual, 'single');
verifySize(testCase, actual, [2, 3]);
verifyEqual(testCase, double(actual), double(velocity) * (t1-t0), 'AbsTol', 5e-9);

increments = single(ones(2, 3, numel(times)) * 1e-6);
actual = get_inter_trans_disp(increments, times, t0, t1, 'displacement_increment');
verifyClass(testCase, actual, 'single');
verifySize(testCase, actual, [2, 3]);
verifyEqual(testCase, double(actual), ones(2, 3) * 1e-6 * (t1-t0)/1e-4, ...
    'AbsTol', 2e-11);
end

function test3000HzVelocitySamplingWithNonalignedSolverSteps(testCase)
prf = 3000;
steps = [15e-6, 0.3 * 1e-3 / 1540];
offset = [1, -2, 0; 4, 3, -6];
slope = [5, 2, -1; -3, 0, 4];
tStart = 0.000137;

for dt = steps
    times = (0:floor(0.0037/dt)) * dt;
    data = linearVelocity(offset, slope, times);
    sensor = velocitySensor(data);
    grid = struct('t_array', times);
    [motion, pulseStarts] = sample_motion_at_prf('kwave', sensor, grid, prf, tStart);
    count = floor((times(end)-tStart) * prf);
    verifySize(testCase, motion.x, [2, count]);
    verifyEqual(testCase, pulseStarts, tStart+(0:count-1)/prf, 'AbsTol', 2e-16);

    for interval = 1:count
        t0 = tStart+(interval-1)/prf;
        t1 = tStart+interval/prf;
        expected = offset * (t1-t0) + slope * (t1^2-t0^2) / 2;
        actual = [motion.x(:,interval), motion.y(:,interval), motion.z(:,interval)];
        verifyEqual(testCase, actual, expected, 'AbsTol', 5e-13);
    end
    verifyLessThanOrEqual(testCase, pulseStarts(end)+1/prf, times(end)+2e-16);
end
end

function testSamplerIncludesFinalPulseWithoutOvershooting(testCase)
times = (0:12) / 12000;
velocity = [1, -2, 3; 4, 0, -6];
sensor = velocitySensor(repmat(velocity, 1, 1, numel(times)));
grid = struct('t_array', times);
[motion, pulseStarts] = sample_motion_at_prf('kwave', sensor, grid, 3000, 0);
verifyEqual(testCase, pulseStarts, (0:2)/3000, 'AbsTol', 2e-16);
verifySize(testCase, motion.x, [2, 3]);
verifyEqual(testCase, [sum(motion.x, 2), sum(motion.y, 2), sum(motion.z, 2)], ...
    velocity * times(end), 'AbsTol', 2e-15);

% This shifted acquisition cannot fit a third complete pulse interval.
tStart = 0.00005;
[motion, pulseStarts] = sample_motion_at_prf('kwave', sensor, grid, 3000, tStart);
verifySize(testCase, motion.x, [2, 2]);
verifyEqual(testCase, pulseStarts, tStart+(0:1)/3000, 'AbsTol', 2e-16);
verifyLessThanOrEqual(testCase, pulseStarts(end)+1/3000, times(end));
end

function data = linearVelocity(offset, slope, times)
data = reshape(offset, size(offset, 1), size(offset, 2), 1) + ...
    reshape(slope, size(slope, 1), size(slope, 2), 1) .* reshape(times, 1, 1, []);
end

function sensor = velocitySensor(data)
sensor.ux = reshape(data(:,1,:), size(data, 1), size(data, 3));
sensor.uy = reshape(data(:,2,:), size(data, 1), size(data, 3));
sensor.uz = reshape(data(:,3,:), size(data, 1), size(data, 3));
end
