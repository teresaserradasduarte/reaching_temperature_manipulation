%% ========================================================================
% --- 3. USER SELECTION: FILTER THE TABLE ---
% =========================================================================
close all

% Mouse
mouse_id = 2;
if length(mouse_id)==1
mouse_name = animals{mouse_id};
else
    mouse_name = 'all_pooled';
end

% Sessions, reach slection
sesses = 1:6;
s_name_short = 'S';
cats = 1;
%cats = [1,2];

% Define your rules simply:
idx_keep = ismember(master_table.mouse, mouse_id) & ... % Which mice?
    ismember(master_table.session, sesses) & ... % Which sessions?
    ismember(master_table.cat_reaches, cats);               % Which categories? (e.g. 1, or [1,2])

% Create your filtered working table
T_filt = master_table(idx_keep, :);

if sum(cats) == 1
    tmp_cat = '_resting_reach';
elseif sum(cats) == 3
    tmp_cat = '_resting_and_lifted_reach';
end

% ---------------------------------------------
% 1. Format the Categories for the Title
if isequal(cats, 1)
    reach_str = 'resting reaches';
elseif isequal(cats, [1, 2]) || isequal(cats, [2, 1])
    reach_str = 'resting & lifted reaches';
else
    reach_str = sprintf('cat %s reaches', strjoin(string(cats), ','));
end

% 2. Format the Sessions for the Title
if length(sesses) == 1
    sess_str = sprintf('session %d', sesses);
elseif isequal(diff(sesses), ones(1, length(sesses)-1)) % If they are consecutive (e.g., 1:4)
    sess_str = sprintf('sessions %d-%d', min(sesses), max(sesses));
    sess_str_s = sprintf('%s%d-%d',s_name_short, min(sesses), max(sesses));
else % If they are jumping around (e.g., [1, 3, 5])
    sess_str = sprintf('sessions %s', strjoin(string(sesses), ','));
end

% Create folder
mouse_out_folder = fullfile(out_folder,mouse_name, [mouse_name,sess_str_s]);
if ~exist(mouse_out_folder, "dir")
    mkdir(mouse_out_folder); 
end


%% ========================================================================
% --- ANIMATION: UNIFIED TEMPORAL PROFILE GENERATOR ---
% =========================================================================
% Generates a fading GIF to visualize adaptation and aftereffects.
% 
% CHOOSE YOUR PLOT TYPE HERE:
% '3D'         -> Plots spatial trajectories (X, Y, Z)
% 'PC1_vs_PC2' -> Plots PC1 vs PC2
% 'PC1_Time'   -> Plots PC1 over the reach time axis
plot_type = 'PC1_Time'; 

% 1. Use the currently filtered table (across all selected sessions)
T_seq = T_filt;
num_reaches_seq = height(T_seq);
if num_reaches_seq == 0
    error('No valid reaches found to animate.');
end

% 2. GIF and Fading Configurations
target_fps  = 5;                  % <--- EASILY CHANGEABLE FPS HERE
delay_time  = 1 / target_fps;      
fade_window = 20;                  % How many reaches to fully fade out to gray
bg_color    = 'w';
base_gray   = [0.85 0.85 0.85];    

% --- 3. PRE-PROCESS REGIONS FOR BASE BLOCKS ---
% Since "Base" reaches were overwritten to "CB" during table creation, 
% we dynamically infer their actual region based on surrounding modulation blocks.
inferred_region = strings(num_reaches_seq, 1);
last_known_region = "BG"; % Fallback

% Look ahead to find the first non-Base region to set the initial state
for i = 1:num_reaches_seq
    if string(T_seq.temp(i)) ~= "Base"
        last_known_region = string(T_seq.region(i));
        break;
    end
end

% Assign regions chronologically
for i = 1:num_reaches_seq
    if string(T_seq.temp(i)) ~= "Base"
        last_known_region = string(T_seq.region(i)); % Update when entering a mod block
    end
    inferred_region(i) = last_known_region; % Apply to Base reaches
end

% --- 4. PRE-CALCULATIONS BASED ON PLOT TYPE ---
if ismember(plot_type, {'PC1_vs_PC2', 'PC1_Time'})
    X_pca = T_seq.posX'; Y_pca = T_seq.posY'; Z_pca = T_seq.posZ';
    data_3d = [X_pca(:), Y_pca(:), Z_pca(:)];
    [coeff, ~, ~, ~, explained] = pca(data_3d, 'Rows', 'complete');
    data_centered = data_3d - mean(data_3d, 1, 'omitnan');
    pc1_map = reshape(data_centered * coeff(:, 1), size(X_pca)); % [Time x Reaches]
    
    if strcmp(plot_type, 'PC1_vs_PC2')
        pc2_map = reshape(data_centered * coeff(:, 2), size(X_pca));
    elseif strcmp(plot_type, 'PC1_Time')
        if exist('t_reach', 'var') && length(t_reach) == size(pc1_map, 1)
            time_axis = t_reach;
            t_label   = 'Time (sec)';
        else
            time_axis = 1:size(pc1_map, 1);
            t_label   = 'Frames';
        end
    end
end

% --- 5. INITIALIZE FIGURE & AXES LIMITS ---
fig_gif = figure('Position', [100, 100, 800, 800], 'Color', bg_color);
ax = axes('Parent', fig_gif);
hold(ax, 'on'); 

% Dynamically set limits, labels, and grid based on plot type
switch plot_type
    case '3D'
        pad = 2; 
        xlim(ax, [min(T_seq.posX(:))-pad, max(T_seq.posX(:))+pad]);
        ylim(ax, [min(T_seq.posY(:))-pad, max(T_seq.posY(:))+pad]);
        zlim(ax, [min(T_seq.posZ(:))-pad, max(T_seq.posZ(:))+pad]);
        xlabel(ax, 'X (mm)'); ylabel(ax, 'Y (mm)'); zlabel(ax, 'Z (mm)');
        view(ax, -53, 25); 
        axis(ax, 'equal');
        grid(ax, 'on'); % <--- GRID ONLY FOR 3D
        title_prefix = '3D Reaches';
        
    case 'PC1_vs_PC2'
        pad_x = 0.1 * (max(pc1_map(:)) - min(pc1_map(:))); if pad_x == 0, pad_x = 1; end
        pad_y = 0.1 * (max(pc2_map(:)) - min(pc2_map(:))); if pad_y == 0, pad_y = 1; end
        xlim(ax, [min(pc1_map(:))-pad_x, max(pc1_map(:))+pad_x]);
        ylim(ax, [min(pc2_map(:))-pad_y, max(pc2_map(:))+pad_y]);
        xlabel(ax, sprintf('PC1 (%.1f%% Var)', explained(1))); 
        ylabel(ax, sprintf('PC2 (%.1f%% Var)', explained(2)));
        grid(ax, 'off'); % <--- NO GRID FOR 2D
        title_prefix = 'PC1 vs PC2';
        
    case 'PC1_Time'
        pad_y = 0.1 * (max(pc1_map(:)) - min(pc1_map(:))); if pad_y == 0, pad_y = 1; end
        xlim(ax, [min(time_axis), max(time_axis)]);
        ylim(ax, [min(pc1_map(:))-pad_y, max(pc1_map(:))+pad_y]);
        xlabel(ax, t_label); 
        ylabel(ax, sprintf('PC1 (%.1f%% Var)', explained(1)));
        grid(ax, 'off'); % <--- NO GRID FOR 2D
        title_prefix = 'PC1 Across Time';
end

% ---> STRICTLY LOCK AXES LIMITS TO PREVENT JUMPING <---
ax.XLimMode = 'manual';
ax.YLimMode = 'manual';
ax.ZLimMode = 'manual';

set(ax, 'LineWidth', 1.5, 'FontSize', 12, 'TickDir', 'out', 'Box', 'off');

% Text Handles for Annotations
txt_block = text(ax, 0.02, 0.98, '', 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold', 'VerticalAlignment', 'top');
txt_trans = text(ax, 0.50, 0.90, '', 'Units', 'normalized', 'FontSize', 18, 'HorizontalAlignment', 'center');
txt_count = text(ax, 0.02, 0.02, '', 'Units', 'normalized', 'FontSize', 12, 'VerticalAlignment', 'bottom');

h_lines = gobjects(num_reaches_seq, 1);
prev_temp = "";

% Filename includes plot type to avoid overwrites
gif_filename = fullfile(mouse_out_folder, sprintf('across_time_%s.gif', plot_type));

% --- 6. LOOP OVER TIME (REACHES) ---
for i = 1:num_reaches_seq
    
    curr_temp   = string(T_seq.temp(i));
    curr_region = inferred_region(i); % <--- USING DYNAMICALLY CORRECTED REGION
    curr_sess   = T_seq.session(i); 
    
    % ---> DYNAMIC TITLE <---
    title(ax, sprintf('%s | Mouse: %s | Session: %d', title_prefix, mouse_name, curr_sess), ...
        'Interpreter', 'none', 'FontSize', 12);
        
    % Map condition to colors
    c_idx = find(cond_names_str == curr_temp, 1);
    if curr_region == "BG",     curr_color = bg_colors{c_idx};
    elseif curr_region == "CB", curr_color = cb_colors{c_idx};
    else,                       curr_color = [0.4 0.4 0.4]; end
    
    % --- Handle Block Transitions ---
    if i == 1 || curr_temp ~= prev_temp
        txt_trans.String = 'BLOCK START';
        txt_trans.Color  = curr_color; 
        extra_delay      = delay_time * 5; 
    else
        txt_trans.String = ''; 
        extra_delay      = delay_time;
    end
    
    % Update Annotations
    txt_block.String = sprintf('Area: %s | Condition: %s', curr_region, curr_temp);
    txt_block.Color  = curr_color;
    txt_count.String = sprintf('Reach: %d / %d', i, num_reaches_seq);
    
    % --- PLOT CURRENT REACH ---
    switch plot_type
        case '3D'
            h_lines(i) = plot3(ax, T_seq.posX(i,:)', T_seq.posY(i,:)', T_seq.posZ(i,:)', 'Color', curr_color, 'LineWidth', 3);
        case 'PC1_vs_PC2'
            h_lines(i) = plot(ax, pc1_map(:,i), pc2_map(:,i), 'Color', curr_color, 'LineWidth', 3);
        case 'PC1_Time'
            h_lines(i) = plot(ax, time_axis, pc1_map(:,i), 'Color', curr_color, 'LineWidth', 3);
    end
    
    % --- Desaturate (Fade) Older Reaches ---
    for j = max(1, i - fade_window) : (i - 1)
        fade_ratio = (i - j) / fade_window; 
        
        h_temp   = string(T_seq.temp(j));
        h_region = inferred_region(j); % <--- USING DYNAMICALLY CORRECTED REGION
        h_idx    = find(cond_names_str == h_temp, 1);
        
        if h_region == "BG",     orig_color = bg_colors{h_idx};
        elseif h_region == "CB", orig_color = cb_colors{h_idx};
        else,                    orig_color = [0.4 0.4 0.4]; end
        
        new_color = orig_color * (1 - fade_ratio) + base_gray * fade_ratio;
        new_lw    = max(0.5, 3 - (2.5 * fade_ratio));
        
        set(h_lines(j), 'Color', new_color, 'LineWidth', new_lw);
    end
    
    % Hide lines older than fade window
    if (i - fade_window - 1) > 0
        set(h_lines(i - fade_window - 1), 'Visible', 'off');
    end
    
    drawnow;
    
    % --- Frame Capture for GIF ---
    frame = getframe(fig_gif); 
    im = frame2im(frame); 
    [imind, cm] = rgb2ind(im, 256); 
    
    if i == 1 
        imwrite(imind, cm, gif_filename, 'gif', 'Loopcount', inf, 'DelayTime', delay_time); 
    else 
        imwrite(imind, cm, gif_filename, 'gif', 'WriteMode', 'append', 'DelayTime', extra_delay); 
    end 
    
    prev_temp = curr_temp;
end

close(fig_gif);
fprintf('Animation saved at %d FPS to: %s\n', target_fps, gif_filename);

