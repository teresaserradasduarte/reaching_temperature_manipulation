%% Reaching conditioned on temperature
clear; close all; clc

%% Load data
raw_folder = 'Z:\shared-paton\teremon\behavior_data';
mat_folder = 'Z:\shared-paton\teremon\TeremonGo\analysed_data\var_files';
out_folder = 'Z:\shared-paton\teremon\TeremonGo\analysed_data\out_files';
% 
% group = '20260201_CheeseGroup';
% animals = {...
%     'Feta',...
%     'Brie',...
%     'Manchego',...
%     'Gruyere',...
%     'Flamengo'};

group = '20260404_WatchesGroup';
animals = {...
    'Casio',...
    'AudemarsPiguet',...
    'Hublot',...
    'FredericConstant',...
    'PatekPhillipe',...
    'Tissot'};
% animal_idx = 5;
% sess_idx = 1;
% mouse = sprintf('%i_%s',animal_idx,animals{animal_idx});
% sess = sprintf('%s%i','TM',sess_idx);
save_flag = true;
sess_type = 'TMBB';

% Normalize reaches position
% 1 - origin is position of water
% 2 - origin is center of resting bar
% 3 - origin is video 0,0,0 in mm
% 4 - origin is video 0,0,0 in px
norm_type = 3;
if norm_type==1
    save_name='origin_water';
elseif norm_type==2
    save_name='origin_restingBar';
elseif norm_type==3
    save_name='origin_zero_mm';
else
    save_name='origin_zero_px';
end
save_mat_name = strcat('temperature_analysis_',save_name,'.mat');


for mou = 2
    for se=1:7

        animal_idx = mou;
        sess_idx = se;
        mouse = sprintf('%i_%s',animal_idx,animals{animal_idx});
        sess = sprintf('%s%i',sess_type,sess_idx);

        %% Load data of single session
        data_path = strcat(mat_folder,filesep,group,filesep,mouse,filesep,sess,filesep,'session_reaching_data_paw.mat');

        if exist(data_path,"file") ~= 0
            load(strcat(mat_folder,filesep,group,filesep,mouse,filesep,sess,filesep,'session_reaching_data_paw.mat'))
            load(strcat(mat_folder,filesep,group,filesep,mouse,filesep,sess,filesep,'log_behavior.mat'))
            sess_name = convertCharsToStrings(sess);

            % Select reaches to look at
            % removel non-poprposeful (mostly drinking)
            reaches_only_resting = (reaches.cat_reach==1 & reaches.purpose_reach == 1);
            reaches_rest_and_lift = ((reaches.cat_reach==1 | reaches.cat_reach==2) & reaches.purpose_reach == 1);
            selected_reaches = reaches_only_resting;

            % Single Session
            close all
            disp(strcat('Running session',{' '},sess_name,'...'))
            new_folder_mat = strcat(mat_folder,filesep,group,filesep,mouse,filesep,sess_name);
            new_folder_out = strcat(out_folder,filesep,group,filesep,mouse,filesep,char(sess_name),filesep,'reaches_temperature',save_name);
            mkdir(new_folder_out)


            %% Convert to mm / change zero
            p2m = [session.video.calib.px2mm.px2mm_xz, session.video.calib.px2mm.px2mm_y, ...
                session.video.calib.px2mm.px2mm_xz];
            width = session.video.width;
            height = session.video.height;
            tm =  reaches.tm_w;
            tm_vel = tm(1:end-1);
            % parts of reach


            reach_choice = reaches.reach_mat;
            reach_choice_otherPaw = reaches.reach_otherPaw_mat;
            %reach_choice = reaches.s_reach_mat;

            if strcmp(mouse_info.paw_pref,'L')
                reaches_y_flipped = abs(reach_choice(:,2,:)-width-1);
                reach_vec = reach_choice;
                reach_vec(:,2,:) = reaches_y_flipped; % dominant paw
                reaches_nonDom_y_flip = abs(reach_choice_otherPaw(:,2,:)-width-1);
                reach_nonDom_vec = reach_choice_otherPaw;
                reach_nonDom_vec(:,2,:) = reaches_nonDom_y_flip; % non-dominant paw
            else
                reach_vec = reach_choice;
                reach_nonDom_vec = reach_choice_otherPaw;
            end

            % Normalize reaches position
            % 1 - origin is position of water
            % 2 - origin is center of resting bar
            % 3 - origin is video 0,0,0 in mm
            % 4 - origin is video 0,0,0 in px
            %norm_type = 2;

            if norm_type ==1  % Origin is water position
                % Convert to mm with (0,0,0)=water
                median_water_vec=nanmedian(reaches.water_reach_mat,1);
                % Replace nans by medians
                medofmed_water_vec = nanmedian(median_water_vec,3);
                median_water_vec(1,1,isnan(median_water_vec(1,1,:))) = repmat(medofmed_water_vec(1),...
                    [1 1 numel(median_water_vec(1,1,isnan(median_water_vec(1,1,:))))]);
                median_water_vec(1,2,isnan(median_water_vec(1,2,:))) = repmat(medofmed_water_vec(2),...
                    [1 1 numel(median_water_vec(1,2,isnan(median_water_vec(1,2,:))))]);
                median_water_vec(1,3,isnan(median_water_vec(1,3,:))) = repmat(medofmed_water_vec(3),...
                    [1 1 numel(median_water_vec(1,3,isnan(median_water_vec(1,3,:))))]);

                reaches_norm=(reach_vec-repmat(median_water_vec,[size(reach_vec,1) 1 1])).*p2m;
                reaches_nonDom_norm=(reach_nonDom_vec-repmat(median_water_vec,[size(reach_vec,1) 1 1])).*p2m;
                origin_pos = (nanmean(nanmedian(reaches.water_reach_mat,1),3)).*p2m;
                origin=origin_pos-origin_pos;

            elseif norm_type ==2 % Origin is center of resting bar
                % Origin
                camA_origin = [81,312];
                camB_origin = [246,381];
                camC_origin = [458,384];
                if strcmp(mouse_info.paw_pref,'L')
                    x_origin = abs(camC_origin(1)-width-1);
                else
                    x_origin = camA_origin(1);
                end
                y_origin = camB_origin(1);
                z_origin = abs(camB_origin(2)-height-1);
                origin_px=[x_origin,y_origin,z_origin];
                origin_rep=repmat(origin_px,[size(reach_vec,1) 1 size(reach_vec,3)]);
                origin = origin_px-origin_px;

                reaches_norm = cat(2,(reach_vec(:,1,:)-origin_rep(:,1,:)).*p2m.px2mm_x,...
                    (reach_vec(:,2:3,:)-origin_rep(:,2:3,:)).*p2m.px2mm_yz);
                reaches_nonDom_norm = cat(2,(reach_nonDom_vec(:,1,:)-origin_rep(:,1,:)).*p2m.px2mm_x,...
                    (reach_nonDom_vec(:,2:3,:)-origin_rep(:,2:3,:)).*p2m.px2mm_yz);

            elseif norm_type ==3 % Origin is zero of video, in mm
                reaches_norm = cat(2,reach_vec(:,1,:).*p2m(1),reach_vec(:,2,:).*p2m(2),reach_vec(:,3,:).*p2m(3));
                reaches_nonDom_norm = cat(2,reach_nonDom_vec(:,1,:).*p2m(1),reach_nonDom_vec(:,2,:).*p2m(2),reach_nonDom_vec(:,3,:).*p2m(3));
                origin = [0,0,0];
            else                % Origin is zero of video, in pixels
                reaches_norm = reach_vec;
                reaches_nonDom_norm = reach_nonDom_vec;
                origin = [0,0,0];
            end

            reaches.reach_mm = reaches_norm;
            reaches.reach_trial_w1 = reaches.reach_trial;
            reaches.reach_trial = reaches.reach_trial_w1-1;

            %%
            % =========================================================================
            % --- 1. Map Trial Indices to Individual Reaches (SAFE FOR ZEROS) ---
            % =========================================================================
            num_reaches = length(reaches.reach_trial);

            % Find which reaches actually occurred during a trial (ignore the 0s)
            valid_r = reaches.reach_trial > 0 & reaches.reach_trial <= behavior.nr_trials;
            valid_t = reaches.reach_trial(valid_r); % The actual trial numbers (1, 2, 3...)

            % --- Preallocate safe logical masks (everything is false by default) ---
            % BG Masks
            bg_base_mask = false(1, num_reaches); bg_base_mask(valid_r) = BG_base.trial_reach_idx(valid_t);
            bg_warm_mask = false(1, num_reaches); bg_warm_mask(valid_r) = BG_warm.trial_reach_idx(valid_t);
            bg_cool_mask = false(1, num_reaches); bg_cool_mask(valid_r) = BG_cool.trial_reach_idx(valid_t);
            bg_cold_mask = false(1, num_reaches); bg_cold_mask(valid_r) = BG_cold.trial_reach_idx(valid_t);

            bg_masks = {bg_base_mask, bg_warm_mask, bg_cool_mask, bg_cold_mask};

            % CB Masks
            cb_base_mask = false(1, num_reaches); cb_base_mask(valid_r) = CB_base.trial_reach_idx(valid_t);
            cb_warm_mask = false(1, num_reaches); cb_warm_mask(valid_r) = CB_warm.trial_reach_idx(valid_t);
            cb_cool_mask = false(1, num_reaches); cb_cool_mask(valid_r) = CB_cool.trial_reach_idx(valid_t);
            cb_cold_mask = false(1, num_reaches); cb_cold_mask(valid_r) = CB_cold.trial_reach_idx(valid_t);

            cb_masks = {cb_base_mask, cb_warm_mask, cb_cool_mask, cb_cold_mask};


            % =========================================================================
            % --- 2. Extract 2D Matrices [Time x Reaches] ---
            % =========================================================================
            pos_x = squeeze(reaches.reach_mm(:, 1, :));
            pos_y = squeeze(reaches.reach_mm(:, 2, :));
            pos_z = squeeze(reaches.reach_mm(:, 3, :));

            spd_x = squeeze(reaches.reach_speed_mat(:, 1, :));
            spd_y = squeeze(reaches.reach_speed_mat(:, 2, :));
            spd_z = squeeze(reaches.reach_speed_mat(:, 3, :));

            % =========================================================================
            % --- 3. Calculate Derived Metrics ---
            % =========================================================================
            % Total 3D Speed
            total_spd = sqrt(spd_x.^2 + spd_y.^2 + spd_z.^2);

            % Cumulative Distance Travelled (Euclidean distance frame-by-frame)
            dist_diff = sqrt(diff(pos_x, 1, 1).^2 + diff(pos_y, 1, 1).^2 + diff(pos_z, 1, 1).^2);
            dist_travelled = [zeros(1, size(pos_x, 2)); cumsum(dist_diff, 1, 'omitnan')];

            % =========================================================================
            % --- 4. Package Data for Looping ---
            % =========================================================================
            % Left column (Position), Right column (Speed)
            plot_data = {pos_x, spd_x;
                pos_y, spd_y;
                pos_z, spd_z;
                dist_travelled, total_spd};

            y_labels = {'x (mm)', 'x (mm/s)';
                'y (mm)', 'y (mm/s)';
                'z (mm)', 'z (mm/s)';
                'Distance (mm)', 'Total Speed (mm/s)'};

            % Define your time axis
            num_time_bins = size(pos_x, 1);
            t_reach = reaches.tm_w;

            % Colors (carrying over from your previous script)
            cond_names = {'Base', 'Warm', 'Cool', 'Cold'};
            bg_colors = {behavior.colors.base_clr, behavior.colors.warm_clr, behavior.colors.cool_clr, behavior.colors.cold_clr};
            cb_colors = {behavior.colors.base_clr, behavior.colors.warm_clr, behavior.colors.cool_clr, behavior.colors.cold_clr};
            figOpt = {'color','w'};
            axeOpt = {'linewidth',1.5,'box','off','GridAlpha',0.05,'ticklength',[1,1]*.01};

            % -------------------------------------------------------------------
            % Select the reach category safely
            %reach_cat_mask = (reaches.cat_reach == 1 | reaches.cat_reach == 2)';
            reach_cat_mask = (selected_reaches)';
            % -------------------------------------------------------------------

            %%
            % =========================================================================
            % --- FIGURE: BG KINEMATICS ---
            % =========================================================================
            % Styling for individual trials
            trial_alpha = 0.08;
            trial_lw    = 1;
            y_pad_ratio = 0.1; % 10% padding for the Y-axis based on medians

            % --- 1. Pre-calculate Subsampled Plotting Masks for BG ---
            plot_masks_bg = cell(1,4);
            n_counts_bg   = zeros(1,4);

            for i = 1:4
                combined_mask = bg_masks{i} & reach_cat_mask;
                n_counts_bg(i) = sum(combined_mask);
                plot_masks_bg{i} = combined_mask;
            end

            max_other_bg = max(n_counts_bg(2:4));
            base_idx_bg = find(plot_masks_bg{1});
            if length(base_idx_bg) > max_other_bg
                shuffled_idx = base_idx_bg(randperm(length(base_idx_bg)));
                keep_idx     = shuffled_idx(1:max_other_bg);
                subsampled_base_mask = false(size(plot_masks_bg{1}));
                subsampled_base_mask(keep_idx) = true;
                plot_masks_bg{1} = subsampled_base_mask;
            end

            figure('Position', [2150, 100, 800, 900], 'Color', 'w');
            for row = 1:4
                for col = 1:2
                    subplot(4, 2, (row-1)*2 + col); hold on;
                    n_text = {};

                    % Initialize trackers to fix Y-limits based ONLY on medians
                    min_med = inf; max_med = -inf;

                    % --- PASS 1: Plot individual reaches (Position ONLY: col == 1) ---
                    if col == 1
                        for i = 1:4
                            combined_mask = bg_masks{i} & reach_cat_mask;
                            plot_mask = plot_masks_bg{i};

                            if any(combined_mask) && any(plot_mask)
                                trials_data = plot_data{row, col}(:, plot_mask);
                                plot(t_reach, trials_data, 'Color', [bg_colors{i}, trial_alpha], ...
                                    'LineWidth', trial_lw, 'HandleVisibility', 'off');
                            end
                        end
                    end

                    % --- PASS 2: Plot all Medians (Foreground) & Track Limits ---
                    for i = 1:4
                        combined_mask = bg_masks{i} & reach_cat_mask;

                        if any(combined_mask)
                            curve = median(plot_data{row, col}(:, combined_mask), 2, 'omitnan');
                            plot(t_reach, curve, 'Color', bg_colors{i}, 'LineWidth', 2, 'DisplayName', cond_names{i});

                            % Track min/max of the median curve for axes limits
                            min_med = min(min_med, min(curve));
                            max_med = max(max_med, max(curve));

                            num_r = sum(combined_mask);
                            n_text{end+1} = sprintf('%s: n = %d', cond_names{i}, num_r);
                        end
                    end

                    % ---> ANNOTATION ONLY IN POSITION COLUMN (col == 1) <---
                    if col == 2 && ~isempty(n_text)
                        text(0.02, 0.98, n_text, 'Units', 'normalized', 'FontSize', 8, ...
                            'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
                    end

                    % Formatting
                    ylabel(y_labels{row, col});
                    xlim([t_reach(1), t_reach(end)]);

                    % ---> RESTORE Y-LIMITS BASED ON MEDIANS <---
                    if ~isinf(min_med)
                        y_range = max_med - min_med;
                        if y_range == 0, y_range = 1; end % Fallback for flat lines
                        ylim([min_med - (y_pad_ratio * y_range), max_med + (y_pad_ratio * y_range)]);
                    end

                    set(gca, 'TickDir', 'out');
                    if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end

                    if row == 1 && col == 1, title('Position'); end
                    if row == 1 && col == 2, title('Speed'); end
                    if row == 4, xlabel('time (sec)'); end

                    xline(0, '--', 'Color', [0.8 0.8 0.8], 'HandleVisibility', 'off');
                    xline(-0.1, '--', 'Color', [0.3 0.3 0.3], 'HandleVisibility', 'off');

                    if row == 4 && col == 1
                        legend('Location', 'southeast', 'Box', 'off');
                    end
                end
            end
            sgtitle('Kinematics: Basal Ganglia (BG)', 'FontWeight', 'bold', 'FontSize', 12);
            saveas(gcf,fullfile(new_folder_out,strcat('kinematics_bg')),'png');

            %
            % =========================================================================
            % --- FIGURE: CB KINEMATICS ---
            % =========================================================================
            % --- 1. Pre-calculate Subsampled Plotting Masks for CB ---
            plot_masks_cb = cell(1,4);
            n_counts_cb   = zeros(1,4);

            for i = 1:4
                combined_mask = cb_masks{i} & reach_cat_mask;
                n_counts_cb(i) = sum(combined_mask);
                plot_masks_cb{i} = combined_mask;
            end

            max_other_cb = max(n_counts_cb(2:4));
            base_idx_cb = find(plot_masks_cb{1});
            if length(base_idx_cb) > max_other_cb
                shuffled_idx = base_idx_cb(randperm(length(base_idx_cb)));
                keep_idx     = shuffled_idx(1:max_other_cb);
                subsampled_base_mask = false(size(plot_masks_cb{1}));
                subsampled_base_mask(keep_idx) = true;
                plot_masks_cb{1} = subsampled_base_mask;
            end

            figure('Position', [3000, 100, 800, 900], 'Color', 'w');
            for row = 1:4
                for col = 1:2
                    subplot(4, 2, (row-1)*2 + col); hold on;
                    n_text = {};

                    % Initialize trackers to fix Y-limits based ONLY on medians
                    min_med = inf; max_med = -inf;

                    % --- PASS 1: Plot individual reaches (Position ONLY: col == 1) ---
                    if col == 1
                        for i = 1:4
                            combined_mask = cb_masks{i} & reach_cat_mask;
                            plot_mask = plot_masks_cb{i};

                            if any(combined_mask) && any(plot_mask)
                                trials_data = plot_data{row, col}(:, plot_mask);
                                plot(t_reach, trials_data, 'Color', [cb_colors{i}, trial_alpha], ...
                                    'LineWidth', trial_lw, 'HandleVisibility', 'off');
                            end
                        end
                    end

                    % --- PASS 2: Plot all Medians (Foreground) & Track Limits ---
                    for i = 1:4
                        combined_mask = cb_masks{i} & reach_cat_mask;

                        if any(combined_mask)
                            curve = median(plot_data{row, col}(:, combined_mask), 2, 'omitnan');
                            plot(t_reach, curve, 'Color', cb_colors{i}, 'LineWidth', 2, 'DisplayName', cond_names{i});

                            % Track min/max of the median curve for axes limits
                            min_med = min(min_med, min(curve));
                            max_med = max(max_med, max(curve));

                            num_r = sum(combined_mask);
                            n_text{end+1} = sprintf('%s: n = %d', cond_names{i}, num_r);
                        end
                    end

                    % ---> ANNOTATION ONLY IN POSITION COLUMN (col == 1) <---
                    if col == 2 && ~isempty(n_text)
                        text(0.02, 0.98, n_text, 'Units', 'normalized', 'FontSize', 8, ...
                            'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
                    end

                    % Formatting
                    ylabel(y_labels{row, col});
                    xlim([t_reach(1), t_reach(end)]);

                    % ---> RESTORE Y-LIMITS BASED ON MEDIANS <---
                    if ~isinf(min_med)
                        y_range = max_med - min_med;
                        if y_range == 0, y_range = 1; end % Fallback for flat lines
                        ylim([min_med - (y_pad_ratio * y_range), max_med + (y_pad_ratio * y_range)]);
                    end

                    set(gca, 'TickDir', 'out');
                    if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end

                    if row == 1 && col == 1, title('Position'); end
                    if row == 1 && col == 2, title('Speed'); end
                    if row == 4, xlabel('time (sec)'); end

                    xline(0, '--', 'Color', [0.8 0.8 0.8], 'HandleVisibility', 'off');
                    xline(-0.1, '--', 'Color', [0.3 0.3 0.3], 'HandleVisibility', 'off');

                    if row == 4 && col == 1
                        legend('Location', 'southeast', 'Box', 'off');
                    end
                end
            end
            sgtitle('Kinematics: Cerebellum (CB)', 'FontWeight', 'bold', 'FontSize', 12);
            saveas(gcf,fullfile(new_folder_out,strcat('kinematics_cb')),'png');


            %%
            % =========================================================================
            % --- FIGURE: 3D REACH TRAJECTORIES & PROJECTIONS (1x2: BG vs CB) ---
            % =========================================================================
            figure('Position', [2500, 250, 1200, 600], 'Color', 'w');
            X = squeeze(reaches_norm(:, 1, :));
            Y = squeeze(reaches_norm(:, 2, :));
            Z = squeeze(reaches_norm(:, 3, :));
            %reach_cat_mask = (reaches_only_resting)';

            % Styling Variables
            mean_r_lw = 3;
            mean_p_lw = 2;
            trial_lw  = 1.1;
            transp    = 0.06;
            transp_mean_proj = 0.9;
            spacing_factor = 0.6; % Distance to the projection walls
            padding_factor = 0.3; % 10% extra space on top/sides to prevent cropping

            for col = 1:2
                subplot(1, 2, col); hold on;

                if col == 1
                    region_masks = bg_masks;
                    region_colors = bg_colors;
                    title_str = 'BG: 3D Mean Kinematics';
                else
                    region_masks = cb_masks;
                    region_colors = cb_colors;
                    title_str = 'CB: 3D Mean Kinematics';
                end

                % --- NEW: Pre-calculate Subsampled Plotting Masks ---
                plot_masks = cell(1,4);
                n_counts   = zeros(1,4);

                for i = 1:4
                    m1 = region_masks{i}; m1 = m1(:)';
                    m2 = reach_cat_mask;  m2 = m2(:)';
                    combined_mask = m1 & m2;
                    n_counts(i) = sum(combined_mask);
                    plot_masks{i} = combined_mask;
                end

                % Find max reaches among Warm/Cool/Cold (indices 2, 3, 4)
                max_other = max(n_counts(2:4));

                % Subsample Base (Index 1)
                base_idx = find(plot_masks{1});
                if length(base_idx) > max_other
                    shuffled_idx = base_idx(randperm(length(base_idx)));
                    keep_idx     = shuffled_idx(1:max_other);

                    subsampled_base_mask = false(size(plot_masks{1}));
                    subsampled_base_mask(keep_idx) = true;
                    plot_masks{1} = subsampled_base_mask;
                end

                % ---------------------------------------------------------------------
                % STEP 1: Plot the Main 3D Means (Using ALL valid reaches)
                % ---------------------------------------------------------------------
                for i = 1:4
                    m1 = region_masks{i}; m1 = m1(:)';
                    m2 = reach_cat_mask;  m2 = m2(:)';
                    combined_mask = m1 & m2;

                    if any(combined_mask)
                        m_x = mean(X(:, combined_mask), 2, 'omitnan');
                        m_y = mean(Y(:, combined_mask), 2, 'omitnan');
                        m_z = mean(Z(:, combined_mask), 2, 'omitnan');

                        plot3(m_x, m_y, m_z, 'Color', region_colors{i}, 'LineWidth', mean_r_lw, 'DisplayName', cond_names{i});
                    end
                end

                % ---------------------------------------------------------------------
                % STEP 2: Format View & Grab Data Limits
                % ---------------------------------------------------------------------
                view(-45, 18);
                set(gca, 'plotboxaspectratio', [1,1,1], 'ticklength', [1,1]*.025, ...
                    'linewidth', 1.5, 'fontsize', 10, 'tickdir', 'out', 'box', 'off');
                xlabel('x (mm)'); ylabel('y (mm)'); zlabel('z (mm)');
                axis image;
                grid on;

                % Get tight limits
                xL = get(gca, 'XLim');
                yL = get(gca, 'YLim');
                zL = get(gca, 'ZLim');

                % ---------------------------------------------------------------------
                % STEP 2.5: Expand Planes AND Add Safety Padding!
                % ---------------------------------------------------------------------
                x_range = xL(2) - xL(1);
                y_range = yL(2) - yL(1);
                z_range = zL(2) - zL(1);

                % Calculate the new pushed-back planes
                wall_y_pos  = yL(2) + (spacing_factor * y_range);
                floor_z_pos = zL(1) - (spacing_factor * z_range);

                % Force axes to expand to planes PLUS add safety padding to the opposite sides
                xlim([xL(1) - (padding_factor * x_range), xL(2) + (padding_factor * x_range)]);
                ylim([yL(1) - (padding_factor * y_range), wall_y_pos]);
                zlim([floor_z_pos, zL(2) + (padding_factor * z_range)]); % <-- This protects the top from clipping!

                oneMat = ones(size(X, 1), 1);

                % ---------------------------------------------------------------------
                % STEP 3: Plot Projections
                % ---------------------------------------------------------------------
                for i = 1:4
                    m1 = region_masks{i}; m1 = m1(:)';
                    m2 = reach_cat_mask;  m2 = m2(:)';
                    combined_mask = m1 & m2;
                    plot_mask = plot_masks{i}; % Extract the subsampled plotting mask

                    if any(combined_mask)
                        % Data for means (using ALL valid reaches)
                        trials_x_all = X(:, combined_mask);
                        trials_y_all = Y(:, combined_mask);
                        trials_z_all = Z(:, combined_mask);

                        m_x = mean(trials_x_all, 2, 'omitnan');
                        m_y = mean(trials_y_all, 2, 'omitnan');
                        m_z = mean(trials_z_all, 2, 'omitnan');

                        % --- INDIVIDUAL PROJECTIONS (Using SUBSAMPLED reaches) ---
                        if any(plot_mask)
                            trials_x_plot = X(:, plot_mask);
                            trials_y_plot = Y(:, plot_mask);
                            trials_z_plot = Z(:, plot_mask);

                            plot3(trials_x_plot, ones(size(trials_x_plot)) .* wall_y_pos, trials_z_plot, ...
                                '-', 'Color', [region_colors{i}, transp], 'LineWidth', trial_lw, 'HandleVisibility', 'off');
                            plot3(trials_x_plot, trials_y_plot, ones(size(trials_z_plot)) .* floor_z_pos, ...
                                '-', 'Color', [region_colors{i}, transp], 'LineWidth', trial_lw, 'HandleVisibility', 'off');
                        end

                        % --- MEAN PROJECTIONS (Using ALL reaches) ---
                        plot3(m_x, oneMat .* wall_y_pos, m_z, ...
                            '-', 'Color', [region_colors{i}, transp_mean_proj], 'LineWidth', mean_p_lw, 'HandleVisibility', 'off');
                        plot3(m_x, m_y, oneMat .* floor_z_pos, ...
                            '-', 'Color', [region_colors{i}, transp_mean_proj], 'LineWidth', mean_p_lw, 'HandleVisibility', 'off');
                    end
                end

                title(title_str);
                if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
                if col == 1, legend('Location', 'best', 'Box', 'off'); end
            end
            sgtitle(sprintf('3D Kinematics (%s)', strrep(save_name, '_', ' ')), 'FontWeight', 'bold', 'FontSize', 12);
            saveas(gcf,fullfile(new_folder_out,strcat('3d_trajectories')),'png');


            %%
            % =========================================================================
            % --- FIGURE: 2D REACH TRAJECTORIES (2x2: XZ and YZ | BG vs CB) ---
            % --- WITH AXES ZOOMED TO THE MEANS & MAX EXTENSION MARKER ---
            % =========================================================================
            figure('Position', [2000, 100, 1000, 800], 'Color', 'w');

            % Configuration Variables
            zoom_pad  = 0.2;  % 20% padding around the means
            ext_frame = 150;  % Frame corresponding to paw max extension
            marker_sz = 8;    % Size of the max extension circle
            transp    = 0.07; % Transparency for individual trials
            trial_lw  = 1 ;
            mean_r_lw = 3;

            for col = 1:2
                % Assign region-specific variables
                if col == 1
                    region_masks  = bg_masks;
                    region_colors = bg_colors;
                    title_prefix  = 'BG';
                else
                    region_masks  = cb_masks;
                    region_colors = cb_colors;
                    title_prefix  = 'CB';
                end

                % --- Pre-calculate Subsampled Plotting Masks ---
                plot_masks = cell(1,4);
                n_counts   = zeros(1,4);

                for i = 1:4
                    m1 = region_masks{i}; m1 = m1(:)';
                    m2 = reach_cat_mask;  m2 = m2(:)';
                    combined_mask = m1 & m2;
                    n_counts(i) = sum(combined_mask);
                    plot_masks{i} = combined_mask;
                end

                % Subsample Base (Index 1) based on the max of Warm/Cool/Cold
                max_other = max(n_counts(2:4));
                base_idx = find(plot_masks{1});
                if length(base_idx) > max_other
                    shuffled_idx = base_idx(randperm(length(base_idx)));
                    keep_idx     = shuffled_idx(1:max_other);

                    subsampled_base_mask = false(size(plot_masks{1}));
                    subsampled_base_mask(keep_idx) = true;
                    plot_masks{1} = subsampled_base_mask;
                end

                % ---------------------------------------------------------------------
                % TOP ROW: X vs Z (Subplots 1 and 2)
                % ---------------------------------------------------------------------
                subplot(2, 2, col); hold on;
                min_mean_x = inf; max_mean_x = -inf;
                min_mean_z1 = inf; max_mean_z1 = -inf;

                % PASS 1: Plot all individual transparent trials (Background)
                for i = 1:4
                    plot_mask = plot_masks{i};
                    if any(plot_mask)
                        trials_x = X(:, plot_mask);
                        trials_z = Z(:, plot_mask);
                        plot(trials_x, trials_z, 'Color', [region_colors{i}, transp], ...
                            'LineWidth', trial_lw, 'HandleVisibility', 'off');
                    end
                end

                % PASS 2: Plot solid mean trajectories and markers (Foreground)
                for i = 1:4
                    m1 = region_masks{i}; m1 = m1(:)';
                    m2 = reach_cat_mask;  m2 = m2(:)';
                    combined_mask = m1 & m2;

                    if any(combined_mask)
                        m_x = mean(X(:, combined_mask), 2, 'omitnan');
                        m_z = mean(Z(:, combined_mask), 2, 'omitnan');

                        % Update bounding box for means
                        min_mean_x = min(min_mean_x, min(m_x));
                        max_mean_x = max(max_mean_x, max(m_x));
                        min_mean_z1 = min(min_mean_z1, min(m_z));
                        max_mean_z1 = max(max_mean_z1, max(m_z));

                        % Plot solid mean trajectory
                        plot(m_x, m_z, 'Color', region_colors{i}, 'LineWidth', mean_r_lw, ...
                            'DisplayName', cond_names{i});

                        % Plot Max Extension Marker (Circle)
                        if length(m_x) >= ext_frame && ~isnan(m_x(ext_frame))
                            plot(m_x(ext_frame), m_z(ext_frame), 'o', ...
                                'MarkerSize', marker_sz, 'MarkerEdgeColor', 'k', ...
                                'MarkerFaceColor', region_colors{i}, 'HandleVisibility', 'off');
                        end
                    end
                end

                title(sprintf('%s: X vs Z', title_prefix));
                xlabel('x (mm)'); ylabel('z (mm)');
                set(gca, 'linewidth', 1.5, 'fontsize', 10, 'tickdir', 'out', 'box', 'off');
                axis equal;

                % Apply zoom limits
                if ~isinf(min_mean_x)
                    rx = max_mean_x - min_mean_x;
                    rz = max_mean_z1 - min_mean_z1;
                    xlim([min_mean_x - zoom_pad*rx, max_mean_x + zoom_pad*rx]);
                    ylim([min_mean_z1 - zoom_pad*rz, max_mean_z1 + zoom_pad*rz]);
                end

                if col == 1
                    legend('Location', 'best', 'Box', 'off');
                end

                % ---------------------------------------------------------------------
                % BOTTOM ROW: Y vs Z (Subplots 3 and 4)
                % ---------------------------------------------------------------------
                subplot(2, 2, col + 2); hold on;
                min_mean_y = inf; max_mean_y = -inf;
                min_mean_z2 = inf; max_mean_z2 = -inf;
                n_text = {}; % Initialize array to hold sample sizes for the bottom plot

                % PASS 1: Plot all individual transparent trials (Background)
                for i = 1:4
                    plot_mask = plot_masks{i};
                    if any(plot_mask)
                        trials_y = Y(:, plot_mask);
                        trials_z = Z(:, plot_mask);
                        plot(trials_y, trials_z, 'Color', [region_colors{i}, transp], ...
                            'LineWidth', trial_lw, 'HandleVisibility', 'off');
                    end
                end

                % PASS 2: Plot solid mean trajectories and markers (Foreground)
                for i = 1:4
                    m1 = region_masks{i}; m1 = m1(:)';
                    m2 = reach_cat_mask;  m2 = m2(:)';
                    combined_mask = m1 & m2;

                    if any(combined_mask)
                        m_y = mean(Y(:, combined_mask), 2, 'omitnan');
                        m_z = mean(Z(:, combined_mask), 2, 'omitnan');

                        % Update bounding box for means
                        min_mean_y = min(min_mean_y, min(m_y));
                        max_mean_y = max(max_mean_y, max(m_y));
                        min_mean_z2 = min(min_mean_z2, min(m_z));
                        max_mean_z2 = max(max_mean_z2, max(m_z));

                        % Plot solid mean trajectory
                        plot(m_y, m_z, 'Color', region_colors{i}, 'LineWidth', mean_r_lw, ...
                            'HandleVisibility', 'off');

                        % Plot Max Extension Marker (Circle)
                        if length(m_y) >= ext_frame && ~isnan(m_y(ext_frame))
                            plot(m_y(ext_frame), m_z(ext_frame), 'o', ...
                                'MarkerSize', marker_sz, 'MarkerEdgeColor', 'k', ...
                                'MarkerFaceColor', region_colors{i}, 'HandleVisibility', 'off');
                        end

                        % Store the reach count for annotation
                        num_r = sum(combined_mask);
                        n_text{end+1} = sprintf('%s: n = %d', cond_names{i}, num_r);
                    end
                end

                % ---> ADD ANNOTATION OUTSIDE THE PLOT ON THE RIGHT <---
                if ~isempty(n_text)
                    text(1.05, 0.5, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                        'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
                end

                title(sprintf('%s: Y vs Z', title_prefix));
                xlabel('y (mm)'); ylabel('z (mm)');
                set(gca, 'linewidth', 1.5, 'fontsize', 10, 'tickdir', 'out', 'box', 'off');
                axis equal;

                % Apply zoom limits
                if ~isinf(min_mean_y)
                    ry = max_mean_y - min_mean_y;
                    rz = max_mean_z2 - min_mean_z2;
                    xlim([min_mean_y - zoom_pad*ry, max_mean_y + zoom_pad*ry]);
                    ylim([min_mean_z2 - zoom_pad*rz, max_mean_z2 + zoom_pad*rz]);
                end
            end

            sgtitle(sprintf('2D Kinematics (%s)', strrep(save_name, '_', ' ')), 'FontWeight', 'bold', 'FontSize', 12);
            saveas(gcf, fullfile(new_folder_out, strcat('2d_trajectories_xz_yz')), 'png');

            %%
            % =========================================================================
            % --- 0. CALCULATE SPATIAL METRICS ---
            % =========================================================================
            % Assuming X and Z are [Time x Reaches] from reaches_norm
            num_reaches = size(X, 2);

            z_at_max_x = nan(1, num_reaches);
            x_at_max_z = nan(1, num_reaches);
            max_z_val  = nan(1, num_reaches);

            for r = 1:num_reaches
                % Find index of Max X
                [~, idx_max_x] = max(X(:, r), [], 'omitnan');
                if ~isnan(idx_max_x) && idx_max_x > 0
                    z_at_max_x(r) = Z(idx_max_x, r);
                end

                % Find index of Max Z
                [max_z, idx_max_z] = max(Z(:, r), [], 'omitnan');
                if ~isnan(idx_max_z) && idx_max_z > 0
                    x_at_max_z(r) = X(idx_max_z, r);
                    max_z_val(r)  = max_z;
                end
            end

            % Package metrics for the loops
            metrics_data  = {z_at_max_x, x_at_max_z, max_z_val};
            metric_names  = {'Z at Max X', 'X at Max Z', 'Max Z'};
            metric_labels = {'Z Position (mm)', 'X Position (mm)', 'Z Position (mm)'};

            % Common Plotting Configurations
            plot_order = [2, 1, 3, 4]; % Warm, Base, Cool, Cold
            regions = {'BG', 'CB'};
            all_masks = {bg_masks, cb_masks};
            all_colors = {bg_colors, cb_colors};

            % =========================================================================
            % --- 0. CALCULATE SPATIAL METRICS ---
            % =========================================================================
            % Assuming X and Z are [Time x Reaches] from reaches_norm
            num_reaches = size(X, 2);

            z_at_max_x = nan(1, num_reaches);
            x_at_max_z = nan(1, num_reaches);
            max_z_val  = nan(1, num_reaches);

            for r = 1:num_reaches
                % Find index of Max X
                [~, idx_max_x] = max(X(:, r), [], 'omitnan');
                if ~isnan(idx_max_x) && idx_max_x > 0
                    z_at_max_x(r) = Z(idx_max_x, r);
                end

                % Find index of Max Z
                [max_z, idx_max_z] = max(Z(:, r), [], 'omitnan');
                if ~isnan(idx_max_z) && idx_max_z > 0
                    x_at_max_z(r) = X(idx_max_z, r);
                    max_z_val(r)  = max_z;
                end
            end

            % Package metrics for the loops
            metrics_data  = {z_at_max_x, x_at_max_z, max_z_val};
            metric_names  = {'Z at Max X', 'X at Max Z', 'Max Z'};
            metric_labels = {'Z Position (mm)', 'X Position (mm)', 'Z Position (mm)'};

            % Common Plotting Configurations
            plot_order = [2, 1, 3, 4]; % Warm, Base, Cool, Cold
            regions = {'BG', 'CB'};
            all_masks = {bg_masks, cb_masks};
            all_colors = {bg_colors, cb_colors};

            %% ========================================================================
            % --- FIGURE 1: SPATIAL METRICS DISTRIBUTIONS (KDE) (3x2) ---
            % =========================================================================
            figure('Position', [2500, 50, 900, 900], 'Color', 'w');

            kde_bandwidth = 0.5; % Adjust for smoothness (smaller = more jagged)
            x_pad_ratio = 0.1;   % 10% padding for the automatic X-axis limits

            for row = 1:3
                current_metric = metrics_data{row};

                % ---> AUTOMATIC X-LIMITS CALCULATION <---
                % Find global min/max for this specific metric across all valid reaches
                % so both BG (col=1) and CB (col=2) share the exact same axis limits.
                valid_data = current_metric(reach_cat_mask);
                valid_data = valid_data(~isnan(valid_data));

                if ~isempty(valid_data)
                    min_val = min(valid_data);
                    max_val = max(valid_data);
                    x_range = max_val - min_val;
                    if x_range == 0, x_range = 1; end % Fallback for flat data
                    auto_xlim = [min_val - (x_pad_ratio * x_range), max_val + (x_pad_ratio * x_range)];
                else
                    auto_xlim = [0, 1]; % Fallback if no data exists
                end

                for col = 1:2
                    subplot(3, 2, (row-1)*2 + col); hold on;

                    region_masks = all_masks{col};
                    region_colors = all_colors{col};
                    n_text = {};

                    for plot_idx = 1:4
                        i = plot_order(plot_idx);

                        m1 = region_masks{i}; m1 = m1(:)';
                        m2 = reach_cat_mask;  m2 = m2(:)';
                        combined_mask = m1 & m2;

                        y_data = current_metric(combined_mask);
                        y_data = y_data(~isnan(y_data)); % Filter out NaNs for ksdensity

                        if length(y_data) > 3
                            [f, xi] = ksdensity(y_data, 'Bandwidth', kde_bandwidth);

                            X_fill = [xi(1), xi, xi(end)];
                            Y_fill = [0, f, 0];

                            patch(X_fill, Y_fill, region_colors{i}, 'FaceAlpha', 0.15, ...
                                'EdgeColor', 'none', 'HandleVisibility', 'off');
                            plot(xi, f, 'Color', region_colors{i}, 'LineWidth', 2, ...
                                'DisplayName', cond_names{i});

                            num_r = length(y_data);
                            n_text{end+1} = sprintf('%s: n = %d', cond_names{i}, num_r);
                        end
                    end

                    % Formatting
                    xlabel(metric_labels{row});
                    ylabel('Probability Density');
                    title(sprintf('%s: %s', regions{col}, metric_names{row}));
                    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'FontSize', 10);

                    % ---> APPLY AUTOMATIC X-LIMITS <---
                    xlim(auto_xlim);

                    ylim_vals = ylim;
                    ylim([0, ylim_vals(2) * 1.1]); % Start at 0, add 10% breathing room on top
                    if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end

                    % Annotations (Top Right)
                    if ~isempty(n_text)
                        text(0.98, 0.98, n_text, 'Units', 'normalized', 'FontSize', 8, ...
                            'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
                    end

                    % Legend (Top Left, only on first column)
                    if col == 1
                        legend('Location', 'northwest', 'Box', 'off');
                    end
                end
            end
            sgtitle('Spatial Metrics Distributions', 'FontWeight', 'bold', 'FontSize', 14);
            saveas(gcf, fullfile(new_folder_out, strcat('spatial_metrics_distributions')), 'png');


            %% ========================================================================
            % --- FIGURE 2: SPATIAL METRICS BOXPLOTS & SCATTER (3x2) ---
            % =========================================================================
            figure('Position', [2500, 50, 900, 900], 'Color', 'w');

            y_pad_ratio = 0.1; % 10% padding for the automatic Y-axis limits

            for row = 1:3
                current_metric = metrics_data{row};

                % ---> AUTOMATIC Y-LIMITS CALCULATION <---
                % Find global min/max for this specific metric across all valid reaches
                % so both BG (col=1) and CB (col=2) share the exact same axis limits.
                valid_data = current_metric(reach_cat_mask);
                valid_data = valid_data(~isnan(valid_data));

                if ~isempty(valid_data)
                    min_val = min(valid_data);
                    max_val = max(valid_data);
                    y_range = max_val - min_val;
                    if y_range == 0, y_range = 1; end % Fallback for flat data
                    auto_ylim = [min_val - (y_pad_ratio * y_range), max_val + (y_pad_ratio * y_range)];
                else
                    auto_ylim = [0, 1]; % Fallback if no data exists
                end

                for col = 1:2
                    subplot(3, 2, (row-1)*2 + col); hold on;

                    region_masks = all_masks{col};
                    region_colors = all_colors{col};

                    % 1. Extract and pad data for the boxplot
                    bp_data = nan(num_reaches, 4);

                    for plot_idx = 1:4
                        i = plot_order(plot_idx);

                        m1 = region_masks{i}; m1 = m1(:)';
                        m2 = reach_cat_mask;  m2 = m2(:)';
                        combined_mask = m1 & m2;

                        y_data = current_metric(combined_mask);
                        y_data = y_data(~isnan(y_data));

                        if ~isempty(y_data)
                            bp_data(1:length(y_data), plot_idx) = y_data(:);
                        end
                    end

                    % 2. Draw Gray Boxplots
                    reordered_labels = cond_names(plot_order);
                    boxplot(bp_data, 'Colors', [0.6 0.6 0.6], 'Symbol', '', ...
                        'Widths', 0.5, 'Labels', reordered_labels);

                    h = findobj(gca, 'Tag', 'Box');
                    set(h, 'LineWidth', 1.5);

                    % 3. Overlay Colored Scatter Points
                    n_text = {};
                    for plot_idx = 1:4
                        i = plot_order(plot_idx);

                        m1 = region_masks{i}; m1 = m1(:)';
                        m2 = reach_cat_mask;  m2 = m2(:)';
                        combined_mask = m1 & m2;

                        y_data = current_metric(combined_mask);
                        y_data = y_data(~isnan(y_data));

                        if ~isempty(y_data)
                            x_jittered = plot_idx + (rand(1, length(y_data)) - 0.5) * 0.3;

                            scatter(x_jittered, y_data, 35, region_colors{i}, 'filled', ...
                                'MarkerEdgeColor', 'w', 'LineWidth', 0.8);

                            num_r = length(y_data);
                            n_text{end+1} = sprintf('%s: n = %d', cond_names{i}, num_r);
                        end
                    end

                    % 4. Formatting
                    ylabel(metric_labels{row});
                    title(sprintf('%s: %s', regions{col}, metric_names{row}));
                    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'FontSize', 10);

                    % ---> APPLY AUTOMATIC Y-LIMITS <---
                    ylim(auto_ylim);

                    if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end

                    % Add 'n' annotations to the top left
                    if ~isempty(n_text)
                        text(0.02, 0.98, n_text, 'Units', 'normalized', 'FontSize', 8, ...
                            'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
                    end
                end
            end
            sgtitle('Spatial Metrics (Boxplots)', 'FontWeight', 'bold', 'FontSize', 14);
            saveas(gcf, fullfile(new_folder_out, strcat('spatial_metrics_boxplots')), 'png');

            %% PCA
            % Extract X, Y, Z (Using normalized reaches to find the true trajectory PC)
            X = squeeze(reaches_norm(:, 1, :));
            Y = squeeze(reaches_norm(:, 2, :));
            Z = squeeze(reaches_norm(:, 3, :));

            % Filter by category to ensure PCA is only trained on valid reaches
            X_filt = X(:, reach_cat_mask);
            Y_filt = Y(:, reach_cat_mask);
            Z_filt = Z(:, reach_cat_mask);

            % Flatten into an [N x 3] matrix for the PCA solver
            data_3d = [X_filt(:), Y_filt(:), Z_filt(:)];

            % 2. Perform PCA safely (Handling any NaNs in the data)
            % Run PCA, ignoring NaNs to calculate the principal coefficients
            coeff = pca(data_3d, 'Rows', 'complete');

            % Center the raw data
            mu = mean(data_3d, 1, 'omitnan');
            data_centered = data_3d - mu;

            % Project the centered data onto the 1st and 2nd Principal Components
            pc1_flat = data_centered * coeff(:, 1);
            pc2_flat = data_centered * coeff(:, 2);

            % Reshape perfectly back into [Time x Reaches]
            pc1_map = reshape(pc1_flat, size(X_filt));
            pc2_map = reshape(pc2_flat, size(X_filt));

            % 3. Filter Masks & Set Up Axes
            num_map_reaches = size(pc1_map, 2);
            reach_axis = 1:num_map_reaches;

            % Filter the logical masks to perfectly match the filtered reaches
            filt_bg = cellfun(@(m) m(reach_cat_mask), bg_masks, 'UniformOutput', false);
            filt_cb = cellfun(@(m) m(reach_cat_mask), cb_masks, 'UniformOutput', false);

            % --- NEW: Pre-calculate Subsampled Plotting Masks for Base Condition ---
            % For BG
            plot_masks_bg = cell(1,4);
            n_counts_bg   = zeros(1,4);
            for i = 1:4
                m = filt_bg{i}; m = m(:)';
                n_counts_bg(i) = sum(m);
                plot_masks_bg{i} = m;
            end
            max_bg = max(n_counts_bg(2:4));
            base_idx_bg = find(plot_masks_bg{1});
            if length(base_idx_bg) > max_bg
                shuffled_idx = base_idx_bg(randperm(length(base_idx_bg)));
                plot_masks_bg{1} = false(size(plot_masks_bg{1}));
                plot_masks_bg{1}(shuffled_idx(1:max_bg)) = true;
            end

            % For CB
            plot_masks_cb = cell(1,4);
            n_counts_cb   = zeros(1,4);
            for i = 1:4
                m = filt_cb{i}; m = m(:)';
                n_counts_cb(i) = sum(m);
                plot_masks_cb{i} = m;
            end
            max_cb = max(n_counts_cb(2:4));
            base_idx_cb = find(plot_masks_cb{1});
            if length(base_idx_cb) > max_cb
                shuffled_idx = base_idx_cb(randperm(length(base_idx_cb)));
                plot_masks_cb{1} = false(size(plot_masks_cb{1}));
                plot_masks_cb{1}(shuffled_idx(1:max_cb)) = true;
            end

            % =========================================================================
            % --- COMBINED FIGURE: PC1/PC2 OVER TIME & PC1 vs PC2 (3x2: BG vs CB) ---
            % =========================================================================
            % Increased figure height to accommodate 3 rows comfortably
            figure('Position', [2200, 50, 1000, 900], 'Color', 'w');

            % -------------------------------------------------------------------------
            % PART 1: MEAN PC1 & PC2 TRAJECTORIES OVER TIME (Rows 1 & 2)
            % -------------------------------------------------------------------------
            pc_maps   = {pc1_map, pc2_map};
            pc_labels = {'PC1', 'PC2'};

            for row = 1:2
                for col = 1:2
                    % Determine subplot index for a 3x2 grid (1, 2, 3, 4)
                    subplot(3, 2, (row-1)*2 + col); hold on;

                    current_pc_map = pc_maps{row};

                    % Assign region-specific variables based on column
                    if col == 1
                        filt_masks    = filt_bg;
                        region_colors = bg_colors;
                        title_prefix  = 'BG';
                    else
                        filt_masks    = filt_cb;
                        region_colors = cb_colors;
                        title_prefix  = 'CB';
                    end

                    n_text = {}; % Store sample sizes

                    % Plot the means for each condition
                    for i = 1:4
                        mask = filt_masks{i};
                        if any(mask)
                            curve = mean(current_pc_map(:, mask), 2, 'omitnan');
                            plot(t_reach, curve, 'Color', region_colors{i}, 'LineWidth', 2, 'DisplayName', cond_names{i});

                            num_r = sum(mask);
                            n_text{end+1} = sprintf('%s: n = %d', cond_names{i}, num_r);
                        end
                    end

                    % Add 'n' text to the top-left of each subplot
                    if ~isempty(n_text) && row==1
                        text(0.02, 0.98, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                            'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
                    end

                    % Styling and Labels
                    ylabel(sprintf('%s (A.U.)', pc_labels{row}));
                    title(sprintf('%s: Mean %s Trajectory', title_prefix, pc_labels{row}));
                    xlim([t_reach(1), t_reach(end)]);
                    set(gca, 'TickDir', 'out', 'box', 'off', 'linewidth', 1.5);

                    % Max extension dashed line
                    xline(0, '--', 'Color', [0.8 0.8 0.8], 'HandleVisibility', 'off', 'LineWidth', 1.5);

                    % Only add X-labels to the second row
                    if row == 2
                        xlabel('Time from Max Extension (s)');
                    else
                        set(gca, 'XTickLabel', []);
                    end

                    if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
                end
            end

            % -------------------------------------------------------------------------
            % PART 2: PC1 vs PC2 TRAJECTORIES ZOOMED TO MEANS (Row 3)
            % -------------------------------------------------------------------------
            % Configuration Variables for the state-space plots
            zoom_pad  = 0.15; % 15% padding around the means
            ext_frame = 150; % Frame corresponding to paw max extension
            marker_sz = 8;   % Size of the max extension circle
            transp    = 0.07;
            trial_lw  = .8;
            mean_r_lw = 3;

            for col = 1:2
                % Assign region-specific variables
                if col == 1
                    filt_masks    = filt_bg;
                    plot_masks    = plot_masks_bg;
                    region_colors = bg_colors;
                    title_prefix  = 'BG';
                else
                    filt_masks    = filt_cb;
                    plot_masks    = plot_masks_cb;
                    region_colors = cb_colors;
                    title_prefix  = 'CB';
                end

                % Subplot index for Row 3 (Slots 5 and 6)
                subplot(3, 2, 4 + col); hold on;

                % Initialize min/max trackers for zooming
                min_mean_pc1 = inf; max_mean_pc1 = -inf;
                min_mean_pc2 = inf; max_mean_pc2 = -inf;

                % ---> PASS 1: Plot all individual transparent trials (Background) <---
                for i = 1:4
                    pm = plot_masks{i}; pm = pm(:)';
                    if any(pm)
                        trials_pc1 = pc1_map(:, pm);
                        trials_pc2 = pc2_map(:, pm);
                        plot(trials_pc1, trials_pc2, 'Color', [region_colors{i}, transp], ...
                            'LineWidth', trial_lw, 'HandleVisibility', 'off');
                    end
                end

                % ---> PASS 2: Plot solid mean trajectories and markers (Foreground) <---
                for i = 1:4
                    m = filt_masks{i}; m = m(:)';
                    if any(m)
                        trials_pc1 = pc1_map(:, m);
                        trials_pc2 = pc2_map(:, m);

                        m_pc1 = mean(trials_pc1, 2, 'omitnan');
                        m_pc2 = mean(trials_pc2, 2, 'omitnan');

                        % Update bounding box for means
                        min_mean_pc1 = min(min_mean_pc1, min(m_pc1));
                        max_mean_pc1 = max(max_mean_pc1, max(m_pc1));
                        min_mean_pc2 = min(min_mean_pc2, min(m_pc2));
                        max_mean_pc2 = max(max_mean_pc2, max(m_pc2));

                        % Plot solid mean trajectory
                        plot(m_pc1, m_pc2, 'Color', region_colors{i}, 'LineWidth', mean_r_lw, ...
                            'DisplayName', cond_names{i});

                        % Plot Max Extension Marker (Circle)
                        if length(m_pc1) >= ext_frame
                            plot(m_pc1(ext_frame), m_pc2(ext_frame), 'o', ...
                                'MarkerSize', marker_sz, 'MarkerEdgeColor', 'k', ...
                                'MarkerFaceColor', region_colors{i}, 'HandleVisibility', 'off');
                        end
                    end
                end

                title(sprintf('%s: PC1 vs PC2', title_prefix));
                xlabel('PC1'); ylabel('PC2');
                set(gca, 'linewidth', 1.5, 'fontsize', 10, 'tickdir', 'out', 'box', 'off');
                axis equal;

                % Apply zoom limits if valid data exists
                if ~isinf(min_mean_pc1)
                    r1 = max_mean_pc1 - min_mean_pc1;
                    r2 = max_mean_pc2 - min_mean_pc2;
                    xlim([min_mean_pc1 - zoom_pad*r1, max_mean_pc1 + zoom_pad*r1]);
                    ylim([min_mean_pc2 - zoom_pad*2*r2, max_mean_pc2 + zoom_pad*2*r2]);
                end
            end

            % -------------------------------------------------------------------------
            % GLOBAL TITLE AND SAVE
            % -------------------------------------------------------------------------
            sgtitle(sprintf('PCA Kinematics (%s)', strrep(save_name, '_', ' ')), 'FontWeight', 'bold', 'FontSize', 12);
            saveas(gcf, fullfile(new_folder_out, strcat('pca_combined_time_and_statespace')), 'png');
            % -----


            %% Distance and speed

            %reach_cat_mask = (reaches.cat_reach == 1 | reaches.cat_reach == 2)';

            % 1. Calculate Euclidean distance from normalized origin
            distance_mm = sqrt(squeeze(reaches_norm(:,1,:)).^2 + ...
                squeeze(reaches_norm(:,2,:)).^2 + ...
                squeeze(reaches_norm(:,3,:)).^2);

            % 2. Calculate velocity (derivative of distance)
            velocity_mm = diff(distance_mm, 1, 1);

            % 3. Pad velocity with NaNs so it matches the time axis length exactly
            % (Using NaN is better than 0 here so the line just naturally starts at bin 2)
            velocity_mm_pad = [nan(1, size(velocity_mm, 2)); velocity_mm];

            % Package the data for a 2-row subplot loop
            plot_data_norm = {distance_mm;
                velocity_mm_pad};

            y_labels_norm = {'Euclidean Dist (mm)', 'Velocity (mm/bin)'};

            % Filter the data matrices
            dist_map = distance_mm(:, reach_cat_mask);
            vel_map  = velocity_mm_pad(:, reach_cat_mask);
            num_map_reaches = size(dist_map, 2);
            reach_axis = 1:num_map_reaches;

            % Filter the logical masks so they perfectly match the filtered reaches
            filt_bg = cellfun(@(m) m(reach_cat_mask), bg_masks, 'UniformOutput', false);
            filt_cb = cellfun(@(m) m(reach_cat_mask), cb_masks, 'UniformOutput', false);

            %% 2. Set Up the Heatmap Figure
            figure('Position', [2000, 200, 1000, 600], 'Color', 'w');
            clrmap = 'pink';
            max_dist = prctile(dist_map(:), 98);
            max_vel  = prctile(vel_map(:), 98);
            %cmp_lim_vel=[0 .3];
            cmp_lim_vel=[0 max_vel];
            %cmp_lim_pos=[2 28];
            cmp_lim_pos=[0 max_dist];


            % --- HEATMAP 1: Displacement ---
            subplot(1, 2, 1);
            imagesc(t_reach, reach_axis, dist_map');
            colormap(gca, clrmap); % Adjust colormap to preference
            clim(cmp_lim_pos);
            %clim([0 max_dist]);
            xlabel('Time from Max Extension (s)');
            ylabel('Reach Number');
            title('Euclidean Distance from Origin');
            set(gca, 'YDir', 'normal', 'TickDir', 'out');
            hold on;
            xline(0, '--', 'Color', [0.8 0.8 0.8], 'LineWidth', 1.5); % Frame 150 alignment line

            % --- HEATMAP 2: Velocity ---
            subplot(1, 2, 2);
            imagesc(t_reach, reach_axis, vel_map');
            colormap(gca, clrmap);
            clim(cmp_lim_vel);
            %clim([0 max_vel]);
            xlabel('Time from Max Extension (s)');
            ylabel('Reach Number');
            title('Velocity of Displacement');
            set(gca, 'YDir', 'normal', 'TickDir', 'out');
            hold on;
            xline(0, '--', 'Color', [0.8 0.8 0.8], 'LineWidth', 1.5);


            % =========================================================================
            % --- 3. HEATMAP RECTANGLES AND LABELS ---
            % =========================================================================
            % Dynamically calculate margins so they scale perfectly regardless of the time axis
            x_span = t_reach(end) - t_reach(1);
            line_x = t_reach(end) + (x_span * 0.03);
            box_x  = t_reach(1);
            box_w  = x_span + (x_span * 0.06);
            text_x = t_reach(end) + (x_span * 0.12);

            temp_indices = {filt_bg{2}, filt_bg{3}, filt_bg{4}, ...
                filt_cb{2}, filt_cb{3}, filt_cb{4}};
            temp_colors = {behavior.colors.warm_clr, behavior.colors.cool_clr, behavior.colors.cold_clr, ...
                behavior.colors.warm_clr, behavior.colors.cool_clr, behavior.colors.cold_clr};

            % Find the blocks dynamically
            bg_manip = filt_bg{2} | filt_bg{3} | filt_bg{4};
            cb_manip = filt_cb{2} | filt_cb{3} | filt_cb{4};

            block_id = nan(1, num_map_reaches);
            block_id(bg_manip) = 1;
            block_id(cb_manip) = 2;
            if all(isnan(block_id)) % Fallback for base-only
                block_id(filt_bg{1}) = 1;
                block_id(filt_cb{1}) = 2;
            end
            block_id = fillmissing(block_id, 'nearest'); % Splits baseline overlaps cleanly

            % Apply side annotations to both heatmaps
            for sp = 1:2
                subplot(1, 2, sp);

                % Draw Temperature Lines
                for c = 1:length(temp_indices)
                    idx = temp_indices{c};
                    if any(idx)
                        starts = find(diff([0, idx, 0]) == 1);
                        ends = find(diff([0, idx, 0]) == -1) - 1;
                        for b = 1:length(starts)
                            plot([line_x line_x], [starts(b)-0.5, ends(b)+0.5], 'Color', temp_colors{c}, 'LineWidth', 6);
                        end
                    end
                end

                % Draw BG Rectangles and Text
                bg_mask = (block_id == 1);
                if any(bg_mask)
                    starts = find(diff([0, bg_mask, 0]) == 1);
                    ends = find(diff([0, bg_mask, 0]) == -1) - 1;
                    for b = 1:length(starts)
                        rectangle('Position', [box_x, starts(b)-0.5, box_w, ends(b)-starts(b)+1], 'EdgeColor', 'k', 'LineWidth', 1.5);
                        text(text_x, mean([starts(b), ends(b)]), 'BG', 'Rotation', -90, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontWeight', 'bold', 'FontSize', 12, 'Color', 'k');
                    end
                end

                % Draw CB Rectangles and Text
                cb_mask = (block_id == 2);
                if any(cb_mask)
                    starts = find(diff([0, cb_mask, 0]) == 1);
                    ends = find(diff([0, cb_mask, 0]) == -1) - 1;
                    for b = 1:length(starts)
                        rectangle('Position', [box_x, starts(b)-0.5, box_w, ends(b)-starts(b)+1], 'EdgeColor', [.4 .4 .4], 'LineWidth', 1.5);
                        text(text_x, mean([starts(b), ends(b)]), 'CB', 'Rotation', -90, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontWeight', 'bold', 'FontSize', 12, 'Color', [.4 .4 .4]);
                    end
                end

                % Pad the X-limit so the text naturally fits inside the figure window
                xlim([t_reach(1), text_x + (x_span * 0.05)]);
                ylim([0.5, num_map_reaches + 0.5]);
                if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
            end

            sgtitle(sprintf('Reaches heatmap (%s)', strrep(save_name, '_', ' ')), ...
                'FontWeight', 'bold', 'FontSize', 12);
            saveas(gcf,fullfile(new_folder_out,strcat('dsitance_vel_heatmap')),'png');



            %%
            % =========================================================================
            % --- 1. SET DYNAMIC PLOT POSITIONS BASED ON NORMALIZATION ---
            % =========================================================================
            if norm_type == 1 % Origin is water (curve slopes DOWN)
                annot_y      = 0.05;       % Near the bottom
                annot_valign = 'bottom';   % Grow upwards from the coordinate
                leg_loc      = 'northeast';% Top-right
            else              % Origin is 0,0,0 (curve slopes UP)
                annot_y      = 0.98;       % Near the top
                annot_valign = 'top';      % Grow downwards from the coordinate
                leg_loc      = 'southeast';% Bottom-right
            end

            % Styling for individual trials and axis limits
            trial_alpha = 0.15;
            trial_lw    = 0.5;
            y_pad_ratio = 0.1; % 10% padding for the Y-axis based on medians

            % Ensure we know the number of reaches to trim masks safely
            n_data_reaches = size(plot_data_norm{1}, 2);

            % --- 1.5 Pre-calculate Subsampled Plotting Masks for BG & CB ---
            plot_masks_bg = cell(1,4); n_counts_bg = zeros(1,4);
            plot_masks_cb = cell(1,4); n_counts_cb = zeros(1,4);

            for i = 1:4
                % BG Mask Prep
                m1 = bg_masks{i}; m1 = m1(:)';
                m2 = reach_cat_mask; m2 = m2(:)';
                cmb_bg = m1 & m2;
                if length(cmb_bg) > n_data_reaches, cmb_bg = cmb_bg(1:n_data_reaches);
                elseif length(cmb_bg) < n_data_reaches, cmb_bg(end+1:n_data_reaches) = false; end
                n_counts_bg(i) = sum(cmb_bg);
                plot_masks_bg{i} = cmb_bg;

                % CB Mask Prep
                m1 = cb_masks{i}; m1 = m1(:)';
                cmb_cb = m1 & m2;
                if length(cmb_cb) > n_data_reaches, cmb_cb = cmb_cb(1:n_data_reaches);
                elseif length(cmb_cb) < n_data_reaches, cmb_cb(end+1:n_data_reaches) = false; end
                n_counts_cb(i) = sum(cmb_cb);
                plot_masks_cb{i} = cmb_cb;
            end

            % Subsample Base for BG (Index 1)
            max_other_bg = max(n_counts_bg(2:4));
            base_idx_bg = find(plot_masks_bg{1});
            if length(base_idx_bg) > max_other_bg
                shuffled_idx = base_idx_bg(randperm(length(base_idx_bg)));
                plot_masks_bg{1} = false(size(plot_masks_bg{1}));
                plot_masks_bg{1}(shuffled_idx(1:max_other_bg)) = true;
            end

            % Subsample Base for CB (Index 1)
            max_other_cb = max(n_counts_cb(2:4));
            base_idx_cb = find(plot_masks_cb{1});
            if length(base_idx_cb) > max_other_cb
                shuffled_idx = base_idx_cb(randperm(length(base_idx_cb)));
                plot_masks_cb{1} = false(size(plot_masks_cb{1}));
                plot_masks_cb{1}(shuffled_idx(1:max_other_cb)) = true;
            end

            % =========================================================================
            % --- 2. FIGURE: EUCLIDEAN DISTANCE & VELOCITY (BG vs CB) ---
            % =========================================================================
            figure('Position', [2500, 100, 1000, 700], 'Color', 'w');
            for row = 1:2
                for col = 1:2
                    subplot(2, 2, (row-1)*2 + col); hold on;
                    n_text = {};

                    % Switch variables based on the column
                    if col == 1
                        region_masks = bg_masks;
                        plot_masks   = plot_masks_bg;
                        region_colors = bg_colors;
                        region_name = 'BG';
                    else
                        region_masks = cb_masks;
                        plot_masks   = plot_masks_cb;
                        region_colors = cb_colors;
                        region_name = 'CB';
                    end

                    % Initialize trackers to fix Y-limits based ONLY on medians
                    min_med = inf; max_med = -inf;

                    % ---> PASS 1: Plot Individual Reaches (ONLY for Distance: row == 1) <---
                    if row == 1
                        for i = 1:4
                            pm = plot_masks{i};
                            if any(pm)
                                trials_data = plot_data_norm{row}(:, pm);
                                plot(t_reach, trials_data, 'Color', [region_colors{i}, trial_alpha], ...
                                    'LineWidth', trial_lw, 'HandleVisibility', 'off');
                            end
                        end
                    end

                    % ---> PASS 2: Plot Medians (Foreground) & Track Limits <---
                    for i = 1:4
                        m1 = region_masks{i}; m1 = m1(:)';
                        m2 = reach_cat_mask; m2 = m2(:)';
                        combined_mask = m1 & m2;

                        % Trimming safety-net
                        if length(combined_mask) > n_data_reaches
                            combined_mask = combined_mask(1:n_data_reaches);
                        elseif length(combined_mask) < n_data_reaches
                            combined_mask(end+1:n_data_reaches) = false;
                        end

                        if any(combined_mask)
                            curve = median(plot_data_norm{row}(:, combined_mask), 2, 'omitnan');
                            plot(t_reach, curve, 'Color', region_colors{i}, 'LineWidth', 2, 'DisplayName', cond_names{i});

                            % Track min/max of the median curve for axes limits
                            min_med = min(min_med, min(curve));
                            max_med = max(max_med, max(curve));

                            num_r = sum(combined_mask);
                            n_text{end+1} = sprintf('%s: n = %d', cond_names{i}, num_r);
                        end
                    end

                    % ---> DYNAMIC ANNOTATION PLACEMENT <---
                    if ~isempty(n_text) && row == 1
                        text(0.02, annot_y, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                            'VerticalAlignment', annot_valign, 'HorizontalAlignment', 'left');
                    end

                    % Formatting
                    xlim([t_reach(1), t_reach(end)]);

                    % ---> RESTORE Y-LIMITS BASED ON MEDIANS <---
                    if ~isinf(min_med)
                        y_range = max_med - min_med;
                        if y_range == 0, y_range = 1; end % Fallback for flat lines
                        ylim([min_med - (y_pad_ratio * y_range), max_med + (y_pad_ratio * y_range)]);
                    end

                    set(gca, 'TickDir', 'out');
                    if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end

                    % Y-labels (only on the left column)
                    if col == 1
                        ylabel(y_labels_norm{row});
                    end

                    % Titles and X-labels
                    if row == 1
                        title(sprintf('%s: Euclidean Distance from Origin', region_name));
                    end
                    if row == 2
                        title(sprintf('%s: Velocity of Displacement', region_name));
                        xlabel('Time (sec)');
                    end

                    % Add dashed alignment lines
                    xline(0, '--', 'Color', [0.8 0.8 0.8], 'HandleVisibility', 'off');
                    xline(-0.1, '--', 'Color', [0.3 0.3 0.3], 'HandleVisibility', 'off');

                    % ---> DYNAMIC LEGEND PLACEMENT <---
                    if row == 1
                        legend('Location', leg_loc, 'Box', 'off');
                    end
                end
            end

            % Title updating based on save_name/norm_type
            sgtitle(sprintf('Euclidean Distance & Velocity: BG vs CB (%s)', strrep(save_name, '_', ' ')), ...
                'FontWeight', 'bold', 'FontSize', 12);
            saveas(gcf,fullfile(new_folder_out,strcat('dsitance_vel')),'png');

            % -------------------------------------------------
            %% 2. Re-align to Movement Start
            % Select the reach category
            reach_cat_mask = (reaches.cat_reach == 1)';
            start_frames = reaches.start_forw.start_forw;
            num_frames_orig = size(pos_x, 1);
            num_reaches = size(pos_x, 2);

            % Find the maximum required shifts to determine the new padded matrix size
            min_rel_frame = 1 - max(start_frames);
            max_rel_frame = num_frames_orig - min(start_frames);

            % Create the new centered frame axis (where 0 = start_forw)
            new_frame_axis = min_rel_frame : max_rel_frame;
            new_num_frames = length(new_frame_axis);
            zero_idx = find(new_frame_axis == 0);

            % Initialize 8 new NaN-filled matrices
            a_pos_x = nan(new_num_frames, num_reaches);
            a_pos_y = nan(new_num_frames, num_reaches);
            a_pos_z = nan(new_num_frames, num_reaches);
            a_spd_x = nan(new_num_frames, num_reaches);
            a_spd_y = nan(new_num_frames, num_reaches);
            a_spd_z = nan(new_num_frames, num_reaches);
            a_dist  = nan(new_num_frames, num_reaches);
            a_tspd  = nan(new_num_frames, num_reaches);

            % Slide each reach into the new matrix based on its unique start frame
            for i = 1:num_reaches
                sf = start_frames(i);
                if isnan(sf) || sf <= 0, continue; end % Skip invalid frames
                idx_start = zero_idx - sf + 1;
                idx_end   = zero_idx - sf + num_frames_orig;

                a_pos_x(idx_start:idx_end, i) = pos_x(:, i);
                a_pos_y(idx_start:idx_end, i) = pos_y(:, i);
                a_pos_z(idx_start:idx_end, i) = pos_z(:, i);
                a_spd_x(idx_start:idx_end, i) = spd_x(:, i);
                a_spd_y(idx_start:idx_end, i) = spd_y(:, i);
                a_spd_z(idx_start:idx_end, i) = spd_z(:, i);
                a_dist(idx_start:idx_end, i)  = dist_travelled(:, i);
                a_tspd(idx_start:idx_end, i)  = total_spd(:, i);
            end

            % 3. Generate New Time Axis & Package
            fps = 400; % <--- Change to actual framerate
            t_reach_aligned = new_frame_axis / fps;

            % Format: Left column represents Position/Dist, Right column represents Speed
            plot_data_aligned = {a_pos_x, a_spd_x;
                a_pos_y, a_spd_y;
                a_pos_z, a_spd_z;
                a_dist,  a_tspd};

            y_labels_kin = {'x (mm)', 'x (mm/s)';
                'y (mm)', 'y (mm/s)';
                'z (mm)', 'z (mm/s)';
                'Distance (mm)', 'Total Speed (mm/s)'};

            view_window = [-0.15, 0.2]; % Focus window around movement start
            idx_in_view = t_reach_aligned >= view_window(1) & t_reach_aligned <= view_window(2);

            % Styling Variables
            trial_alpha = 0.15;
            trial_lw    = 0.5;
            y_pad_ratio = 0.1;
            n_data_reaches = size(plot_data_aligned{1, 1}, 2);

            % --- Pre-calculate Subsampled Plotting Masks for BG & CB ---
            plot_masks_bg = cell(1,4); n_counts_bg = zeros(1,4);
            plot_masks_cb = cell(1,4); n_counts_cb = zeros(1,4);

            for i = 1:4
                % BG Masks
                m1 = bg_masks{i}; m1 = m1(:)';
                m2 = reach_cat_mask; m2 = m2(:)';
                cmb = m1 & m2;
                if length(cmb) > n_data_reaches, cmb = cmb(1:n_data_reaches);
                elseif length(cmb) < n_data_reaches, cmb(end+1:n_data_reaches) = false; end
                n_counts_bg(i) = sum(cmb);
                plot_masks_bg{i} = cmb;

                % CB Masks
                m1 = cb_masks{i}; m1 = m1(:)';
                cmb = m1 & m2;
                if length(cmb) > n_data_reaches, cmb = cmb(1:n_data_reaches);
                elseif length(cmb) < n_data_reaches, cmb(end+1:n_data_reaches) = false; end
                n_counts_cb(i) = sum(cmb);
                plot_masks_cb{i} = cmb;
            end

            % Subsample Base (BG)
            max_other_bg = max(n_counts_bg(2:4));
            base_idx_bg = find(plot_masks_bg{1});
            if length(base_idx_bg) > max_other_bg
                shuffled = base_idx_bg(randperm(length(base_idx_bg)));
                plot_masks_bg{1} = false(size(plot_masks_bg{1}));
                plot_masks_bg{1}(shuffled(1:max_other_bg)) = true;
            end

            % Subsample Base (CB)
            max_other_cb = max(n_counts_cb(2:4));
            base_idx_cb = find(plot_masks_cb{1});
            if length(base_idx_cb) > max_other_cb
                shuffled = base_idx_cb(randperm(length(base_idx_cb)));
                plot_masks_cb{1} = false(size(plot_masks_cb{1}));
                plot_masks_cb{1}(shuffled(1:max_other_cb)) = true;
            end

            % =========================================================================
            % --- FIGURE 1: BG KINEMATICS (ALIGNED) ---
            % =========================================================================
            figure('Position', [2150, 100, 800, 900], 'Color', 'w');
            for row = 1:4
                for col = 1:2
                    subplot(4, 2, (row-1)*2 + col); hold on;
                    n_text = {};
                    min_med = inf; max_med = -inf;

                    % ---> PASS 1: Plot Individual Reaches (Position/Dist ONLY: col == 1) <---
                    if col == 1
                        for i = 1:4
                            pm = plot_masks_bg{i};
                            if any(pm)
                                trials_data = plot_data_aligned{row, col}(:, pm);
                                plot(t_reach_aligned, trials_data, 'Color', [bg_colors{i}, trial_alpha], ...
                                    'LineWidth', trial_lw, 'HandleVisibility', 'off');
                            end
                        end
                    end

                    % ---> PASS 2: Plot Medians (Foreground) & Track Limits <---
                    for i = 1:4
                        m1 = bg_masks{i}; m1 = m1(:)';
                        m2 = reach_cat_mask; m2 = m2(:)';
                        combined_mask = m1 & m2;

                        if length(combined_mask) > n_data_reaches
                            combined_mask = combined_mask(1:n_data_reaches);
                        elseif length(combined_mask) < n_data_reaches
                            combined_mask(end+1:n_data_reaches) = false;
                        end

                        if any(combined_mask)
                            curve = median(plot_data_aligned{row, col}(:, combined_mask), 2, 'omitnan');
                            plot(t_reach_aligned, curve, 'Color', bg_colors{i}, 'LineWidth', 2, 'DisplayName', cond_names{i});

                            % Update limits using only points visible in the window!
                            if any(idx_in_view)
                                min_med = min(min_med, min(curve(idx_in_view)));
                                max_med = max(max_med, max(curve(idx_in_view)));
                            end

                            num_r = sum(combined_mask);
                            n_text{end+1} = sprintf('%s: n = %d', cond_names{i}, num_r);
                        end
                    end

                    % Add annotation to Position column only
                    if col == 1 && ~isempty(n_text)
                        text(0.02, 0.98, n_text, 'Units', 'normalized', 'FontSize', 8, ...
                            'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
                    end

                    % Formatting
                    ylabel(y_labels_kin{row, col});
                    xlim(view_window);

                    % Set dynamic Y-limits based tightly on the zoomed medians
                    if ~isinf(min_med)
                        y_range = max_med - min_med;
                        if y_range == 0, y_range = 1; end
                        ylim([min_med - (y_pad_ratio * y_range), max_med + (y_pad_ratio * y_range)]);
                    end

                    set(gca, 'TickDir', 'out');
                    if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
                    if row == 1 && col == 1, title('Position'); end
                    if row == 1 && col == 2, title('Speed'); end
                    if row == 4, xlabel('Time from Movement Start (sec)'); end

                    xline(0, '--', 'Color', [0.3 0.3 0.3], 'HandleVisibility', 'off');
                    if row == 4 && col == 1
                        legend('Location', 'southeast', 'Box', 'off');
                    end
                end
            end
            sgtitle('Aligned Kinematics: Basal Ganglia (BG)', 'FontWeight', 'bold', 'FontSize', 12);
            saveas(gcf,fullfile(new_folder_out,strcat('kinematics_bg_aligned_start',save_name)),'png');

            % =========================================================================
            % --- FIGURE 2: CB KINEMATICS (ALIGNED) ---
            % =========================================================================
            figure('Position', [3000, 100, 800, 900], 'Color', 'w');
            for row = 1:4
                for col = 1:2
                    subplot(4, 2, (row-1)*2 + col); hold on;
                    n_text = {};
                    min_med = inf; max_med = -inf;

                    % ---> PASS 1: Plot Individual Reaches (Position/Dist ONLY: col == 1) <---
                    if col == 1
                        for i = 1:4
                            pm = plot_masks_cb{i};
                            if any(pm)
                                trials_data = plot_data_aligned{row, col}(:, pm);
                                plot(t_reach_aligned, trials_data, 'Color', [cb_colors{i}, trial_alpha], ...
                                    'LineWidth', trial_lw, 'HandleVisibility', 'off');
                            end
                        end
                    end

                    % ---> PASS 2: Plot Medians (Foreground) & Track Limits <---
                    for i = 1:4
                        m1 = cb_masks{i}; m1 = m1(:)';
                        m2 = reach_cat_mask; m2 = m2(:)';
                        combined_mask = m1 & m2;

                        if length(combined_mask) > n_data_reaches
                            combined_mask = combined_mask(1:n_data_reaches);
                        elseif length(combined_mask) < n_data_reaches
                            combined_mask(end+1:n_data_reaches) = false;
                        end

                        if any(combined_mask)
                            curve = median(plot_data_aligned{row, col}(:, combined_mask), 2, 'omitnan');
                            plot(t_reach_aligned, curve, 'Color', cb_colors{i}, 'LineWidth', 2, 'DisplayName', cond_names{i});

                            % Update limits using only points visible in the window!
                            if any(idx_in_view)
                                min_med = min(min_med, min(curve(idx_in_view)));
                                max_med = max(max_med, max(curve(idx_in_view)));
                            end

                            num_r = sum(combined_mask);
                            n_text{end+1} = sprintf('%s: n = %d', cond_names{i}, num_r);
                        end
                    end

                    % Add annotation to Position column only
                    if col == 1 && ~isempty(n_text)
                        text(0.02, 0.98, n_text, 'Units', 'normalized', 'FontSize', 8, ...
                            'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
                    end

                    % Formatting
                    ylabel(y_labels_kin{row, col});
                    xlim(view_window);

                    % Set dynamic Y-limits based tightly on the zoomed medians
                    if ~isinf(min_med)
                        y_range = max_med - min_med;
                        if y_range == 0, y_range = 1; end
                        ylim([min_med - (y_pad_ratio * y_range), max_med + (y_pad_ratio * y_range)]);
                    end

                    set(gca, 'TickDir', 'out');
                    if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
                    if row == 1 && col == 1, title('Position'); end
                    if row == 1 && col == 2, title('Speed'); end
                    if row == 4, xlabel('Time from Movement Start (sec)'); end

                    xline(0, '--', 'Color', [0.3 0.3 0.3], 'HandleVisibility', 'off');
                    if row == 4 && col == 1
                        legend('Location', 'southeast', 'Box', 'off');
                    end
                end
            end
            sgtitle('Aligned Kinematics: Cerebellum (CB)', 'FontWeight', 'bold', 'FontSize', 12);
            saveas(gcf,fullfile(new_folder_out,strcat('kinematics_cb_aligned_start',save_name)),'png');


            %% Tortuosity
            tortuosity=reaches.start_forw.tortuosity_forw_mat;
            % Select the reach category
            reach_cat_mask = (reaches_only_resting)'; % Row vector check

            %
            % =========================================================================
            % --- FIGURE: TORTUOSITY BOXPLOTS & SCATTER (1x2: BG vs CB) ---
            % =========================================================================
            figure('Position', [2500, 100, 900, 500], 'Color', 'w');

            % Define the regions for the loop to keep code clean
            regions = {'BG', 'CB'};
            all_masks = {bg_masks, cb_masks};
            all_colors = {bg_colors, cb_colors};

            for col = 1:2
                subplot(1, 2, col); hold on;

                region_masks = all_masks{col};
                region_colors = all_colors{col};

                % ---------------------------------------------------------------------
                % 1. Extract and pad data for the boxplot
                % ---------------------------------------------------------------------
                % (We pad with NaNs so MATLAB can plot multiple groups easily)
                bp_data = nan(length(tortuosity), 4);

                for i = 1:4
                    % Force masks to row vectors and combine
                    m1 = region_masks{i}; m1 = m1(:)';
                    m2 = reach_cat_mask;  m2 = m2(:)';
                    combined_mask = m1 & m2;

                    y_data = tortuosity(combined_mask);
                    if ~isempty(y_data)
                        bp_data(1:length(y_data), i) = y_data(:);
                    end
                end

                % ---------------------------------------------------------------------
                % 2. Draw the Light Gray Boxplots (Underneath the scatter)
                % ---------------------------------------------------------------------
                boxplot(bp_data, 'Colors', [0.6 0.6 0.6], 'Symbol', '', ...
                    'Widths', 0.5, 'Labels', cond_names);

                % Make the boxplot lines slightly thicker for visibility
                h = findobj(gca, 'Tag', 'Box');
                set(h, 'LineWidth', 1.5);

                % ---------------------------------------------------------------------
                % 3. Overlay the Custom Colored Scatter Points
                % ---------------------------------------------------------------------
                n_text = {};

                for i = 1:4
                    m1 = region_masks{i}; m1 = m1(:)';
                    m2 = reach_cat_mask;  m2 = m2(:)';
                    combined_mask = m1 & m2;

                    y_data = tortuosity(combined_mask);

                    if ~isempty(y_data)
                        % Add random X-jitter (+/- 0.15 around the center 'i')
                        x_jittered = i + (rand(1, length(y_data)) - 0.5) * 0.3;

                        % Plot colored points with white contours
                        scatter(x_jittered, y_data, 35, region_colors{i}, 'filled', ...
                            'MarkerEdgeColor', 'w', 'LineWidth', 0.8);

                        num_r = length(y_data);
                        n_text{end+1} = sprintf('%s: n = %d', cond_names{i}, num_r);
                    end
                end

                % ---------------------------------------------------------------------
                % 4. Formatting
                % ---------------------------------------------------------------------
                ylabel('Tortuosity'); % Update this if your metric has a specific unit!
                title(sprintf('%s: Reach Tortuosity', regions{col}));
                set(gca, 'TickDir', 'out');
                if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
                ylim([1 2.5])

                % Add 'n' annotations to the top left
                if ~isempty(n_text)
                    text(0.02, 0.98, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                        'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
                end
            end

            sgtitle('Tortuosity per Reach', 'FontWeight', 'bold', 'FontSize', 12);
            saveas(gcf,fullfile(new_folder_out,strcat('tortuoisity')),'png');

            %% Duration of reaches

            % Extract the FULL array so the logical masks in the loop align perfectly
            dur_reaches = reaches.start_forw.dur_forw_mat;

            % =========================================================================
            % --- FIGURE: DURATION BOXPLOTS & SCATTER (1x2: BG vs CB) ---
            % =========================================================================
            figure('Position', [2500, 100, 900, 500], 'Color', 'w');

            % ---> SET YOUR DESIRED Y-AXIS LIMITS HERE <---
            custom_ylim = [0.058, 0.25];

            % ---> SET THE CUSTOM PLOTTING ORDER (Warm, Base, Cool, Cold) <---
            % Assuming original indices: 1=Base, 2=Warm, 3=Cool, 4=Cold
            plot_order = [2, 1, 3, 4];

            % Define the regions for the loop to keep code clean
            regions = {'BG', 'CB'};
            all_masks = {bg_masks, cb_masks};
            all_colors = {bg_colors, cb_colors};

            for col = 1:2
                subplot(1, 2, col); hold on;

                region_masks = all_masks{col};
                region_colors = all_colors{col};

                % ---------------------------------------------------------------------
                % 1. Extract and pad data for the boxplot (Mapped to new order)
                % ---------------------------------------------------------------------
                bp_data = nan(length(dur_reaches), 4);

                for plot_idx = 1:4
                    % Get the actual condition index based on the desired plot order
                    i = plot_order(plot_idx);

                    % Force masks to row vectors and combine
                    m1 = region_masks{i}; m1 = m1(:)';
                    m2 = reach_cat_mask;  m2 = m2(:)';
                    combined_mask = m1 & m2;

                    % Extract data (already in seconds)
                    y_data = dur_reaches(combined_mask);

                    if ~isempty(y_data)
                        % Store in bp_data using 'plot_idx' so it plots from left to right
                        bp_data(1:length(y_data), plot_idx) = y_data(:);
                    end
                end

                % ---------------------------------------------------------------------
                % 2. Draw the Light Gray Boxplots (Underneath the scatter)
                % ---------------------------------------------------------------------
                % Reorder the labels to match the new plotting order
                reordered_labels = cond_names(plot_order);

                boxplot(bp_data, 'Colors', [0.6 0.6 0.6], 'Symbol', '', ...
                    'Widths', 0.5, 'Labels', reordered_labels);

                % Make the boxplot lines slightly thicker for visibility
                h = findobj(gca, 'Tag', 'Box');
                set(h, 'LineWidth', 1.5);

                % ---------------------------------------------------------------------
                % 3. Overlay the Custom Colored Scatter Points
                % ---------------------------------------------------------------------
                n_text = {};
                for plot_idx = 1:4
                    i = plot_order(plot_idx);

                    m1 = region_masks{i}; m1 = m1(:)';
                    m2 = reach_cat_mask;  m2 = m2(:)';
                    combined_mask = m1 & m2;

                    y_data = dur_reaches(combined_mask);

                    if ~isempty(y_data)
                        % Add random X-jitter centered around 'plot_idx' (1, 2, 3, or 4)
                        x_jittered = plot_idx + (rand(1, length(y_data)) - 0.5) * 0.3;

                        % Plot colored points with white contours
                        scatter(x_jittered, y_data, 35, region_colors{i}, 'filled', ...
                            'MarkerEdgeColor', 'w', 'LineWidth', 0.8);

                        num_r = length(y_data);
                        n_text{end+1} = sprintf('%s: n = %d', cond_names{i}, num_r);
                    end
                end

                % ---------------------------------------------------------------------
                % 4. Formatting
                % ---------------------------------------------------------------------
                ylabel('Duration (sec)');
                title(sprintf('%s: Reach Duration', regions{col}));
                set(gca, 'TickDir', 'out');

                % ---> APPLY CUSTOM Y-LIMITS <---
                ylim(custom_ylim);

                if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end

                % Add 'n' annotations to the top left (Now listed in the new order)
                if ~isempty(n_text)
                    text(0.02, 0.98, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                        'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
                end
            end

            sgtitle('Duration per Reach', 'FontWeight', 'bold', 'FontSize', 12);
            saveas(gcf, fullfile(new_folder_out, strcat('reach_duration')), 'png');

            %%
            % =========================================================================
            % --- FIGURE: DURATION DISTRIBUTIONS (KDE) (1x2: BG vs CB) ---
            % =========================================================================
            figure('Position', [2500, 100, 900, 500], 'Color', 'w');

            custom_xlim =[0.058, 0.25];

            % ---> SET THE CUSTOM PLOTTING ORDER (Warm, Base, Cool, Cold) <---
            plot_order = [2, 1, 3, 4];
            kde_bandwidth = 0.015;

            % Define the regions for the loop to keep code clean
            regions = {'BG', 'CB'};
            all_masks = {bg_masks, cb_masks};
            all_colors = {bg_colors, cb_colors};

            for col = 1:2
                subplot(1, 2, col); hold on;

                region_masks = all_masks{col};
                region_colors = all_colors{col};
                n_text = {};

                % ---------------------------------------------------------------------
                % 1. Extract and Plot Density Distributions (KDE)
                % ---------------------------------------------------------------------
                for plot_idx = 1:4
                    % Get the actual condition index based on the desired plot order
                    i = plot_order(plot_idx);

                    % Force masks to row vectors and combine
                    m1 = region_masks{i}; m1 = m1(:)';
                    m2 = reach_cat_mask;  m2 = m2(:)';
                    combined_mask = m1 & m2;

                    % Extract data (already in seconds)
                    y_data = dur_reaches(combined_mask);


                    if length(y_data) > 3 % ksdensity needs at least a few points
                        % Calculate Kernel Density Estimate
                        [f, xi] = ksdensity(y_data, 'Bandwidth', kde_bandwidth);

                        % Close the polygon for the shaded fill
                        X_fill = [xi(1), xi, xi(end)];
                        Y_fill = [0, f, 0];

                        % Plot the semi-transparent shaded area
                        patch(X_fill, Y_fill, region_colors{i}, 'FaceAlpha', 0.15, ...
                            'EdgeColor', 'none', 'HandleVisibility', 'off');

                        % Plot the solid outline
                        plot(xi, f, 'Color', region_colors{i}, 'LineWidth', 2, ...
                            'DisplayName', cond_names{i});

                        num_r = length(y_data);
                        n_text{end+1} = sprintf('%s: n = %d', cond_names{i}, num_r);
                    end
                end

                % ---------------------------------------------------------------------
                % 2. Formatting
                % ---------------------------------------------------------------------
                xlabel('Duration (sec)');
                ylabel('Probability Density');
                title(sprintf('%s: Reach Duration Distribution', regions{col}));
                set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'FontSize', 10);

                % ---> APPLY LIMITS <---
                xlim(custom_xlim);
                ylim_vals = ylim;
                ylim([0, ylim_vals(2) * 1.1]); % Start at 0, add 10% breathing room on top

                if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end

                % Add 'n' annotations to the TOP RIGHT
                if ~isempty(n_text)
                    text(0.98, 0.98, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                        'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
                end

                % Add legend to the TOP LEFT
                if col == 1
                    legend('Location', 'northwest', 'Box', 'off');
                end
            end

            sgtitle('Reach Duration Distributions', 'FontWeight', 'bold', 'FontSize', 12);
            saveas(gcf, fullfile(new_folder_out, strcat('reach_duration_distribution')), 'png');



            %% Save
            pos_xyz = cat(3,pos_x,pos_y,pos_z);
            spd_xyz = cat(3,spd_x,spd_y,spd_z);
            fig.cond_names = cond_names;
            fig.bg_colors = bg_colors;
            fig.cb_colors = cb_colors;
            fig.figOpt = figOpt;
            fig.axeOpt = axeOpt;
            cat_reach = reaches.cat_reach;
            suc_reach = reaches.success_reach;
            hit_reach = reaches.hit_reach;
            trial_reach = reaches.reach_trial;

            save(fullfile(mat_folder,group,mouse,sess,save_mat_name),'norm_type','reaches_norm',...
                'pos_xyz',"spd_xyz","total_spd","dist_travelled","fig",'cat_reach',...
                'distance_mm',"velocity_mm_pad","tortuosity","suc_reach",'hit_reach',...
                'trial_reach',"bg_masks","cb_masks", "t_reach","dur_reaches",...
                't_reach_aligned','plot_data_aligned');
        end
    end
end

