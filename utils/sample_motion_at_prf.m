function [motion, vec_T] = sample_motion_at_prf(model_type, sim_data, time_info, prf, t_start)
%SAMPLE_MOTION_AT_PRF Sample simulated motion over ultrasound pulse periods.
%
% The ultrasound RF simulation uses one scatterer distribution per pulse
% transmission. This function converts k-Wave velocities or FEM displacement
% increments into displacement increments between consecutive pulse times.
%
% Inputs:
%   model_type : "kwave" for k-Wave sensor data or "fem" for FEM data.
%   sim_data   : k-Wave sensor_data_shear structure (velocities in m/s) or
%                FEM increments [m], arranged as
%                [num_nodes, 3 components, num_time_samples]. FEM sample k+1
%                is the increment from time sample k to k+1.
%   time_info  : kWaveGrid object for k-Wave data or FEM TimeVector [s].
%   prf        : Ultrasound pulse repetition frequency [Hz].
%   t_start    : Time of the first ultrasound pulse [s]. Defaults to 0.
%
% Outputs:
%   motion : Structure with fields x, y and z, each arranged as
%            [num_spatial_samples, num_pulse_intervals], in metres.
%   vec_T  : Start time of each sampled pulse interval [s]. A pulse at the
%            last stored time is included; incomplete intervals are omitted.

if nargin < 5
    t_start = 0;
end

model_type = lower(string(model_type));
switch model_type
    case "kwave"
        motion_data = permute(cat(3, sim_data.ux, sim_data.uy, sim_data.uz), [1 3 2]);
        time_vector = time_info.t_array;
        motion_type = "velocity";
    case "fem"
        motion_data = sim_data;
        time_vector = time_info;
        motion_type = "displacement_increment";
    otherwise
        error('model_type must be "kwave" or "fem".')
end

time_vector = time_vector(:).';
if numel(time_vector) < 2 || numel(time_vector) ~= size(motion_data, 3) || ...
        any(~isfinite(time_vector)) || any(diff(time_vector) <= 0) || ...
        size(motion_data, 2) ~= 3
    error('Motion must have three components and an increasing time vector.')
end
if ~isscalar(prf) || ~isfinite(prf) || prf <= 0
    error('prf must be a positive finite scalar.')
end

time_tol = 10*eps(max(1, max(abs(time_vector))));
t_end = time_vector(end);
if ~isscalar(t_start) || ~isfinite(t_start) || ...
        t_start < time_vector(1)-time_tol || t_start > t_end+time_tol
    error('t_start is outside time_vector.')
end
t_start = min(max(t_start, time_vector(1)), t_end);

% Construct pulse times from integer indices to avoid cumulative time drift.
num_intervals = floor((t_end-t_start+time_tol)*prf);
pulse_times = t_start + (0:num_intervals)/prf;
pulse_times(end) = min(pulse_times(end), t_end);
vec_T = pulse_times(1:end-1);

motion.x = zeros(size(motion_data, 1), num_intervals, 'like', motion_data);
motion.y = zeros(size(motion_data, 1), num_intervals, 'like', motion_data);
motion.z = zeros(size(motion_data, 1), num_intervals, 'like', motion_data);

for i = 1:num_intervals
    disp_interval = get_inter_trans_disp(motion_data, time_vector, ...
        pulse_times(i), pulse_times(i+1), motion_type);
    motion.x(:,i) = disp_interval(:,1);
    motion.y(:,i) = disp_interval(:,2);
    motion.z(:,i) = disp_interval(:,3);
end
end
