function disp_interval = get_inter_trans_disp(motion_data, time_vector, ...
    t_current, t_next, motion_type)
%GET_INTER_TRANS_DISP Displacement between two ultrasound pulse times.
%
% motion_data is [num_spatial_samples, components, num_time_samples].
% time_vector, t_current and t_next are in seconds.
%
% motion_type is "velocity" (default) or "displacement_increment":
%   velocity: samples are in m/s. Integrate their piecewise-linear
%             interpolation with the trapezoidal rule, including partial
%             source intervals at the pulse boundaries.
%   displacement_increment: samples are in metres. Sample k+1 is the
%             displacement increment from time_vector(k) to time_vector(k+1).
%             Weight each increment by the fraction of its interval covered.
%             This equals interpolating cumulative displacement at the two
%             pulse times and subtracting. The first sample sets a common
%             reference offset and does not contribute to the difference.
%
% The output has size [num_spatial_samples, components], in metres.

if nargin < 5
    motion_type = "velocity";
end
motion_type = lower(string(motion_type));
if ~isscalar(motion_type) || ...
        ~any(motion_type == ["velocity", "displacement_increment"])
    error('motion_type must be "velocity" or "displacement_increment".')
end

time_vector = time_vector(:).';
if numel(time_vector) < 2 || numel(time_vector) ~= size(motion_data, 3) || ...
        any(~isfinite(time_vector)) || any(diff(time_vector) <= 0)
    error('time_vector must be increasing and match the motion time dimension.')
end
if ~isscalar(t_current) || ~isscalar(t_next) || ...
        ~isfinite(t_current) || ~isfinite(t_next) || t_next < t_current
    error('Pulse times must be finite scalars with t_next >= t_current.')
end

time_tol = 10*eps(max(1, max(abs(time_vector))));
if t_current < time_vector(1)-time_tol || t_next > time_vector(end)+time_tol
    error('Pulse interval is outside time_vector.')
end
% Clamp roundoff at the recorded endpoints, without extrapolating motion.
t_current = min(max(t_current, time_vector(1)), time_vector(end));
t_next = min(max(t_next, time_vector(1)), time_vector(end));

disp_interval = zeros(size(motion_data, 1), size(motion_data, 2), ...
    'like', motion_data);
if t_next == t_current
    return
end

idx_first = find(time_vector <= t_current, 1, 'last');
idx_last = find(time_vector >= t_next, 1, 'first') - 1;

for idx = idx_first:idx_last
    delta_t = time_vector(idx+1)-time_vector(idx);
    left = max(t_current, time_vector(idx));
    right = min(t_next, time_vector(idx+1));
    duration = right-left;

    if motion_type == "velocity"
        fraction_left = (left-time_vector(idx))/delta_t;
        fraction_right = (right-time_vector(idx))/delta_t;
        velocity_left = (1-fraction_left).*motion_data(:,:,idx) + ...
            fraction_left.*motion_data(:,:,idx+1);
        velocity_right = (1-fraction_right).*motion_data(:,:,idx) + ...
            fraction_right.*motion_data(:,:,idx+1);
        disp_interval = disp_interval + ...
            (duration/2).*(velocity_left+velocity_right);
    else
        disp_interval = disp_interval + ...
            (duration/delta_t).*motion_data(:,:,idx+1);
    end
end

disp_interval(isnan(disp_interval)) = 0;
end
