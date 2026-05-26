function [reach_pks, reach_locs] = find_reaches_custom(pos, min_height, min_rise, min_dist, varargin)
% FIND_REACHES_CUSTOM
%
% Strategy:
%   - Real reaches are the first peak of an upward movement
%   - For REACH trials: peak is followed by a drop (paw comes back)
%   - For DRINK trials: peak is followed by a plateau (paw stays up)
%   - In both cases, the peak itself is valid — we want it
%   - Plateau RIPPLES on an already-elevated signal are NOT valid
%
% The key discriminator is whether the signal was rising FROM BELOW
% (real reach) vs already sitting near the peak level (ripple/plateau noise)
%
% Optional name-value parameters:
%   speed_thresh     - min abs speed to confirm real movement  (default 2)
%   speed_window     - frames around candidate for speed check (default 15)
%   lookahead        - frames ahead to find true local max     (default 30)
%   baseline_window  - frames before reach to measure baseline (default 50)
%   baseline_margin  - how far below peak baseline must be     (default 15)

    % --- parse optional params ---
    p = inputParser;
    addParameter(p, 'speed_thresh',    2,  @isnumeric);
    addParameter(p, 'speed_window',    15, @isnumeric);
    addParameter(p, 'lookahead',       30, @isnumeric);
    addParameter(p, 'baseline_window', 50, @isnumeric);
    addParameter(p, 'baseline_margin', 15, @isnumeric);
    parse(p, varargin{:});
    speed_thresh    = p.Results.speed_thresh;
    speed_window    = p.Results.speed_window;
    lookahead       = p.Results.lookahead;
    baseline_window = p.Results.baseline_window;
    baseline_margin = p.Results.baseline_margin;

    
    % --- NaN guard ---
    nan_mask = isnan(pos);
    if any(nan_mask)
        % fill NaNs with interpolation so findpeaks works correctly
        pos(nan_mask) = interp1(find(~nan_mask), pos(~nan_mask), ...
            find(nan_mask), 'linear', 'extrap');
    end

    % --- compute speed ---
    speed = [0; diff(pos(:))];

    % --- initial peak candidates ---
    [c_pks, c_locs] = findpeaks(pos, 'MinPeakHeight', min_height, ...
                                     'MinPeakDistance', min_dist);

    reach_pks  = [];
    reach_locs = [];

    for i = 1:length(c_locs)
        loc = c_locs(i);
        val = c_pks(i);

        % -----------------------------------------------------------------
        % STEP 1: walk forward to find the TRUE local maximum
        % -----------------------------------------------------------------
        look_end = min(loc + lookahead, length(pos));
        [true_val, offset] = max(pos(loc:look_end));
        true_loc = loc + offset - 1;
        loc = true_loc;
        val = true_val;

        % -----------------------------------------------------------------
        % STEP 2: check that a real movement occurred using speed
        % Plateau ripples have near-zero speed approaching the peak
        % Check speed on the APPROACH (before peak), not after
        % -----------------------------------------------------------------
        spd_start = max(1, loc - speed_window);
        approach_speed = max(abs(speed(spd_start:loc)));

        if approach_speed < speed_thresh
            continue   % no real movement approaching this peak — skip
        end

        % -----------------------------------------------------------------
        % STEP 3: check minimum rise from preceding trough
        % -----------------------------------------------------------------
        if isempty(reach_locs)
            search_start = 1;
        else
            search_start = reach_locs(end);
        end
        trough_val  = min(pos(search_start:loc));
        actual_rise = val - trough_val;

        if actual_rise < min_rise
            continue
        end

        % -----------------------------------------------------------------
        % STEP 4: confirm the signal was genuinely lower BEFORE the peak
        % This rejects ripples on a sustained plateau:
        % a real reach must come from a baseline well below the peak
        % -----------------------------------------------------------------
        % STEP 4 fix: handle case where baseline window hits start of signal
        baseline_start = max(1, loc - baseline_window);
        baseline_end   = max(1, loc - speed_window);

        if baseline_end <= baseline_start
            % window too close to start — use what we have
            came_from_below = true;
        else
            baseline_val    = min(pos(baseline_start:baseline_end));
            came_from_below = (val - baseline_val) >= baseline_margin;
        end

        if ~came_from_below
            continue   % signal was already near peak level — plateau ripple
        end

        reach_locs(end+1, 1) = loc;
        reach_pks(end+1, 1)  = val;
    end
end