%% Daily figure - from log files
clear; close all; clc
% SOLVE: LABELS WHEN THEWRE IS MORW THAN 1 BG OR CB BLOCKS

%% Load data

person = 'teresa';
%person = 'simon';
if strcmp(person,'teresa')
    raw_folder = 'G:\Shared drives\PatonLab\Learning Lab Team Folder Dropbox\Data\TeremonGo';
elseif strcmp(person,'simon')
    raw_folder = 'D:\Learning Lab Dropbox\Learning Lab Team Folder\Patlab protocols\data\TD\behavior_data\raw_data';
end
group = '20260404_WatchesGroup';
temp_dir = 'temperatureData';
%setup = 'headfixed_dynamicTarget';
animals = {...
    'Casio',...
    'AudemarsPiguet',...
    'Hublot',...
    'FredericConstant',...
    'PatekPhillipe',...
    'Tissot'};
animal_idx = 1;
mouse = sprintf('%i_%s',animal_idx,animals{animal_idx});
        
% SESSION
sess_idx = 1;
session = sprintf('%s%i','TM',sess_idx);

% Save output
var_folder = fullfile(raw_folder,"analysed_data/","var_files/",group,mouse,session);
if ~exist(var_folder,"dir"), mkdir(var_folder); end
out_folder =  fullfile(raw_folder,"analysed_data/","out_files/",group,mouse,session);
if ~exist(out_folder,"dir"), mkdir(out_folder); end

% Figure properties
axeOpt = {'linewidth',1.5,'box','off','GridAlpha',0.05,'ticklength',[1,1]*.01,'fontsize',10, 'TickDir','out'};

%% Path
rootdir = strcat(raw_folder,filesep,group,filesep,filesep,mouse,filesep,session);
tempdir = strcat(raw_folder,filesep,temp_dir,filesep,mouse,filesep,session);
%rootdir = pwd;

% Search string
searchstr_log = '*GlobalLogInt';
%searchstr_load_cells = '*paws_loadCells';
searchstr_cam = '*cam_metadata';
%searchstr_water_pos = '*WaterPosition_steps';


% Files
%files_load = wildcardsearch(rootdir, searchstr_load_cells,true);
files_log = wildcardsearch(rootdir, searchstr_log,true);
files_cam = wildcardsearch(rootdir, searchstr_cam,true);
%files_water = wildcardsearch(rootdir, searchstr_water_pos,true);


%% READ LOG
% read log file and write on it
%read_log = [];
read_log_all = [];
%read_paws_all = [];
read_cam = [];
%read_water = [];
ind_last_trial_available_tmp = [];
ind_first_trial_available_tmp = [];
n_logs = size(files_log,1);

for i=1:n_logs
    % read water position -------------------
    %read_water_temp = csvread(char(files_water(i,1)));   
    %read_water = cat(1,read_water,read_water_temp);

    % read cam ------------------------------
    if (sess_idx<4 && animal_idx<5)
        read_cam_temp = dlmread(char(files_cam(i,1)),',');
    else
        read_cam_temp = extract_cam_meta(char(files_cam(i,1)));
    end
    read_cam = cat(1,read_cam,read_cam_temp);

    % % read load cells ----------------------
    % temp_load = csvread(char(files_load(i,1)));
    % read_paws_all = cat(1,read_paws_all,temp_load);
    % paws_play = read_paws_all(:,2);
    % paws_time = read_paws_all(:,1);

    % read log ---------------------------------
    read_log_temp = csvread(char(files_log(i,1)));
    read_log_all = cat(1,read_log_all,read_log_temp);

    % find trials
    trial_available_tmp = find(read_log_temp(:,2)==10);
    
    % find trials start and end
    first_trial_available = trial_available_tmp(1);
    last_trial_available = trial_available_tmp(end);

    ind_first_trial_available_tmp = cat(1,ind_first_trial_available_tmp,...
        first_trial_available+(i-1));
    ind_last_trial_available_tmp = cat(1,ind_last_trial_available_tmp,...
        last_trial_available+(i-1));
        % read log only full trials
    % read_log = cat(1,read_log,...
    %     read_log_temp(1:last_trial_available,:),...
    %     zeros(1,2)); 
end

ind_last_trial_available = cumsum(ind_last_trial_available_tmp);
if size(files_log,1)>1
    ind_first_trial_available = ind_first_trial_available_tmp+...
        cat(1,0,ind_last_trial_available(1:end-1));
else
    ind_first_trial_available = ind_first_trial_available_tmp;
end


% logs
logs = read_log_all(:,2);
sess_start_ind = find(logs==1001); sess_start_ind = sess_start_ind(1);
timelog = read_log_all(:,1);
timelog(timelog<0)=nan;
session_duration = read_log_all(end-1,1)-read_log_all(sess_start_ind,1); % in sec

%% LOG INFO 
% some of this was computed above, repeated here to make sure everything
% works smoothly even if the session crushed midway :)

% Find relevant moments of trial
% push/pull & trial available
trial_available_all_ind = find(read_log_all(:,2)==10);

% trial init, reach, iti
trial_init_ind=find(logs==2);
water_delivered_ind=find(logs==3);
reached_really_ind=find(logs==31);
ITIs_start_ind=find(logs==4);
manual_water_ind=find(logs==300);
all_pulls_ind = find(logs==-11 | logs==2);
% invalid/jumped trials
water_cleaned_ind=find(logs==30);
reached_ind = sort(cat(1,reached_really_ind,water_cleaned_ind));
iti_pull_ind = find(read_log_all(1:length(timelog)-1,2)==-11);
inval_push_ind = find(read_log_all(1:length(timelog)-1,2)==-10);

if (length(trial_available_all_ind) == length(trial_init_ind)+1)
    trial_available_ind = trial_available_all_ind(1:end-1);
else
    trial_available_ind = trial_available_all_ind;
end
% remove incomplete trials
trial_available_to_start_ind = setdiff(trial_available_all_ind,ind_last_trial_available);
end_prev_trial_ind = setdiff(trial_available_all_ind,ind_first_trial_available);


% Nr of trials
nr_trials = length(reached_ind);
trials_vec = 1:nr_trials;
nr_ITIs = length(ITIs_start_ind);

% Nr of invalid attempts
nr_inval_push = length(inval_push_ind);
nr_iti_pull = length(iti_pull_ind);

% Count of manual before init
count_manual_before_init = length(find(logs(trial_init_ind-1)==300))+...
    length(find(logs(trial_init_ind-2)==300));

%% Find trial available and trial init within blocks
threshold_ITI = 0;

% Time of...
trial_available_time = timelog(trial_available_ind);
init_time = timelog(trial_init_ind);
water_delivery_time = timelog(water_delivered_ind);
reach_time = timelog(reached_ind);
ITI_time = timelog(ITIs_start_ind);
invalPush_time = timelog(inval_push_ind);
itiPull_time = timelog(iti_pull_ind);
all_Pulls_times = timelog(all_pulls_ind);% REMOVE EARLY ITI PULLS

% Time to...
timeto_init = init_time-trial_available_time;
if length(init_time)>length(ITI_time)
    timeto_iti = init_time(2:end-1)-ITI_time(1:end-1);
else
    timeto_iti = init_time(2:end)-ITI_time(1:end-1);
end
if length(reach_time)<length(init_time)
    init_time=init_time(1:end-1);
end
timeto_reach = reach_time-init_time;
% Only keep pulls that happened AFTER the very first ITI
valid_itiPull_time = itiPull_time(itiPull_time >= min(ITI_time));
timeto_ITIpull = arrayfun(@(p) p - max(ITI_time(ITI_time < p)), valid_itiPull_time);

timeto_ITIpull_clean = timeto_ITIpull(timeto_ITIpull>threshold_ITI);
timeto_every_pull = cat(1,timeto_ITIpull_clean,timeto_iti);
timeto_first_pull = arrayfun(@(s) min([all_Pulls_times(all_Pulls_times > s + threshold_ITI); NaN]) - s, ITI_time);
timeto_every_pull_noClean = cat(1,timeto_ITIpull,timeto_iti);

pulls_timeto.timeto_init = timeto_init;
pulls_timeto.timeto_iti = timeto_iti;
pulls_timeto.timeto_reach = timeto_reach;
pulls_timeto.timeto_first_pull = timeto_first_pull;
pulls_timeto.timeto_every_pull = timeto_every_pull;
pulls_timeto.timeto_every_pull_noClean = timeto_every_pull_noClean;

% Distribution of all interesting durations
norm = 'count';
bw =.2;
figure
subplot(231)
histogram(timeto_ITIpull, 'BinWidth', bw, 'FaceColor', [.9 .9 .9], 'FaceAlpha', 0.5);
hold on 
histogram(timeto_ITIpull_clean, 'BinWidth', bw, 'FaceColor', [.5 .5 .5], 'FaceAlpha', 0.5);
xlabel('time from iti to pull within iti (s)')
ylabel(norm)
set(gca,axeOpt{:})
xlim([-.5 6])

subplot(232)
histogram(timeto_iti, 'BinWidth', bw, 'FaceColor', [.5 .5 .5], 'FaceAlpha', 0.5);
xlabel('time from iti start to valid pull (s)')
xlim([4.5 12])
set(gca,axeOpt{:})

subplot(233)
histogram(timeto_every_pull_noClean, 'BinWidth', bw, 'FaceColor', [.5 .5 .5], 'FaceAlpha', 0.5);
xlabel('time from iti to every pull (s)')
set(gca,axeOpt{:})
xlim([0 12])

subplot(236)
histogram(timeto_first_pull, 'BinWidth', bw, 'FaceColor', [.5 .5 .5], 'FaceAlpha', 0.5);
xlabel(sprintf('time to first pull withouts pulls < %i s (s)',threshold_ITI))
%ylabel(norm)
xlim([0 12])
set(gca,axeOpt{:})

subplot(235)
histogram(timeto_init, 'BinWidth', bw, 'FaceColor', [.5 .5 .5], 'FaceAlpha', 0.5);
xlabel('time to init from available (s)')
%ylabel(norm)
xlim([-.5 8])
set(gca,axeOpt{:})

subplot(234)
histogram(timeto_reach, 'BinWidth', bw/2, 'FaceColor', [.5 .5 .5], 'FaceAlpha', 0.5);
xlabel('time to reach from init (s)')
ylabel(norm)
xlim([-.5 3])
set(gca,axeOpt{:})

set(gcf,'Position',[2115         220        1257         682],'color','w')
sgtitle(sprintf('Time distributions - %s, %s', session, mouse), 'FontWeight', 'bold', 'FontSize', 12, 'Interpreter','none');

saveas(gcf,fullfile(out_folder,'distributions_init_times'),'png');

%% PULL RATES
clean_ITIpull_times = itiPull_time(timeto_ITIpull > threshold_ITI);
abs_time_every = cat(1, clean_ITIpull_times(:), init_time(2:end)); 
abs_time_every_noClean = cat(1, itiPull_time(:), init_time(2:end)); 

% Convolve pulls to have rates
bin_width = 0.05; % e.g., 50 ms bins
max_time = 15;    % look at the first 15 seconds of each trial
sig_pk = .7;
k = gausskernel('sig',sig_pk,'binwidth',bin_width);
bin_edges = 0:bin_width:max_time; 
nr_trials = length(ITI_time);

% Initialize count matrices
bin_counts_every = zeros(length(bin_edges)-1, nr_trials);
bin_counts_every_noClean = zeros(length(bin_edges)-1, nr_trials);
bin_counts_first = zeros(length(bin_edges)-1, nr_trials);

% Loop through trials to bin the events
for tt = 1:nr_trials
    % --- EVERY PULL ---
    if tt < nr_trials
        next_iti = ITI_time(tt+1);
    else
        next_iti = ITI_time(tt) + max_time;
    end
    % Find the times of pulls that occurred during THIS trial
    pulls_this_trial_abs = abs_time_every(abs_time_every >= ITI_time(tt) & abs_time_every < next_iti);
    pulls_this_trial_rel = pulls_this_trial_abs - ITI_time(tt);
    bin_counts_every(:, tt) = histcounts(pulls_this_trial_rel, bin_edges);

    % Not cleaned
    pulls_this_trial_abs_noClean = abs_time_every_noClean(abs_time_every_noClean >= ITI_time(tt) & abs_time_every_noClean < next_iti);
    pulls_this_trial_rel_noClean = pulls_this_trial_abs_noClean - ITI_time(tt);
    bin_counts_every_noClean(:, tt) = histcounts(pulls_this_trial_rel_noClean, bin_edges);

    % --- FIRST PULL ---
    if ~isnan(timeto_first_pull(tt))
        bin_counts_first(:, tt) = histcounts(timeto_first_pull(tt), bin_edges);
    end
end

% Convolve with your Gaussian kernel
pull_rates_every = conv2(k.pdf, 1, bin_counts_every ./ bin_width, "same");
pull_rates_every_noClean = conv2(k.pdf, 1, bin_counts_every_noClean ./ bin_width, "same");
pull_rates_first = conv2(k.pdf, 1, bin_counts_first ./ bin_width, "same");

% Check pulls
%figure
%subplot(131), imagesc(bin_counts_every')
%subplot(132), imagesc(bin_counts_first')
%subplot(133), imagesc(bin_counts_every_noClean')

%% Figure: Simplified Rates (Tall Heatmaps, Bone Colormap)
% Group your variables and titles for a clean loop
rates = {pull_rates_every, pull_rates_first, pull_rates_every_noClean};
titles = {'Every Pull', 'First Pull Only', 'Every Pull (No threshold)'};

% Axes setup
valid_time_bins = size(pull_rates_every, 1);
time_axis = linspace(bin_edges(1), bin_edges(end), valid_time_bins); 
nr_trials = size(pull_rates_every, 2);
trial_axis = 1:nr_trials;
x_lim_val = [0, time_axis(end)]; 

% Figure setup
figure('Position', [2000, 200, 1250, 650], 'Color', 'w'); % Increased height to 800
axeOpt = {'linewidth', 1.5, 'box', 'off', 'TickDir', 'out', 'fontsize', 10};

for i = 1:3
    % =====================================================================
    % --- ROW 1: MEAN CURVES --- (Occupies 1 slot)
    % =====================================================================
    subplot(3, 3, i); hold on;
    
    % Calculate global mean across all trials
    curve = mean(rates{i}, 2, 'omitnan');
    plot(time_axis, curve, 'Color', 'k', 'LineWidth', 2);
    
    % Find peak and draw dashed line
    [max_val, max_idx] = max(curve);
    if max_val > 0
        xline(time_axis(max_idx), '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5);
    end
    
    title(titles{i});
    if i == 1, ylabel('Rate (Hz)'); end
    xlim(x_lim_val);
    set(gca, axeOpt{:}, 'XTickLabel', []); % Hide X-labels to connect nicely with heatmap

    % =====================================================================
    % --- ROWS 2 & 3: HEATMAPS --- (Occupies 2 slots vertically)
    % =====================================================================
    % Slots: i=1 -> [4, 7], i=2 -> [5, 8], i=3 -> [6, 9]
    subplot(3, 3, [i + 3, i + 6]); hold on;
    
    % Plot heatmap (transpose to put trials on Y axis)
    imagesc(time_axis, trial_axis, rates{i}');
    
    % Set colormap to bone for ALL plots
    colormap(gca, 'bone');
    
    clim([0, max(rates{i}(:))]); 
    xlabel('Time from ITI start (s)');
    if i == 1, ylabel('Trial Number'); end
    xlim(x_lim_val);
    set(gca, 'YDir', 'normal', axeOpt{:});
end

sgtitle(sprintf('Pull Rates (threshold = %i s) - %s, %s', threshold_ITI, mouse, session), 'FontWeight', 'bold', 'FontSize', 12, 'Interpreter','none');

% Save outputs
saveas(gcf, fullfile(out_folder, 'pull_rates_simple'), 'png');
%print(gcf, fullfile(out_folder, 'pull_rates_simple.pdf'), '-dpdf', '-painters');



%% TIME TO REACH
% Define new bins strictly for 0 to 5 seconds
bin_width = 0.05; 
max_time_reach = 5; 
bin_edges_reach = -1:bin_width:max_time_reach; 
nr_trials_reach = length(timeto_reach);
sig_pk_r = .3;
kr = gausskernel('sig',sig_pk_r,'binwidth',bin_width);
bin_edges = 0:bin_width:max_time; 
nr_trials = length(ITI_time);

%  Bin the reach latencies
bin_counts_reach = zeros(length(bin_edges_reach)-1, nr_trials_reach);
for tt = 1:nr_trials_reach
    % Only include valid reaches that happen within our 5-second window
    if ~isnan(timeto_reach(tt)) && timeto_reach(tt) >= 0 && timeto_reach(tt) <= max_time_reach
        bin_counts_reach(:, tt) = histcounts(timeto_reach(tt), bin_edges_reach);
    end
end

% Convolve to get the smooth rates
reach_rates = conv2(kr.pdf, 1, bin_counts_reach ./ bin_width, "same");

% Figure Reach time
% Axes setup
valid_time_bins_reach = size(reach_rates, 1);
time_axis_reach = linspace(bin_edges_reach(1), bin_edges_reach(end), valid_time_bins_reach); 
nr_trials_reach = size(reach_rates, 2);
trial_axis_reaches = 1:nr_trials_reach;
x_lim_val = [0, time_axis_reach(end)]; 

% Figure setup
figure('Position', [2000, 200, 420, 650], 'Color', 'w'); % Tall, single-column figure
axeOpt = {'linewidth', 1.5, 'box', 'off', 'TickDir', 'out', 'fontsize', 10};

% =====================================================================
% --- ROW 1: MEAN CURVE --- (Occupies 1 slot)
% =====================================================================
subplot(3, 1, 1); hold on;

% Calculate global mean across all trials
curve = mean(reach_rates, 2, 'omitnan');
plot(time_axis_reach, curve, 'Color', 'k', 'LineWidth', 2);

% Find peak and draw dashed line
[max_val, max_idx] = max(curve);
if max_val > 0
    xline(time_axis_reach(max_idx), '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5);
end

title('Average Time to Reach');
ylabel('Rate (Hz)');
xlim(x_lim_val);
set(gca, axeOpt{:}, 'XTickLabel', []); % Hide X-labels to connect cleanly with heatmap

% =====================================================================
% --- ROWS 2 & 3: HEATMAP --- (Occupies 2 slots vertically)
% =====================================================================
subplot(3, 1, [2, 3]); hold on;

% Plot heatmap (transpose to put trials on Y axis)
imagesc(time_axis_reach, trial_axis_reaches, reach_rates');

% Set colormap to bone
colormap(gca, 'bone');

clim([0, max(reach_rates(:))]); 
xlabel('Time from Init (s)');
ylabel('Trial Number');
xlim(x_lim_val);
set(gca, 'YDir', 'normal', axeOpt{:});

sgtitle(sprintf('Reach Rates Overview - %s', session), 'FontWeight', 'bold', 'FontSize', 12);
% Save outputs
saveas(gcf, fullfile(out_folder, 'reach_rates_simple'), 'png');
%print(gcf, fullfile(out_folder, 'reach_rates_simple.pdf'), '-dpdf', '-painters');


%% Check sync'ing
syncCam = read_cam(:,3);

% exclude jumps (bug)
to_exclude_down = find(diff(syncCam)<-2.148E9);
to_exclude_up = find(diff(syncCam)>2.148E9);
to_exclude_frame = find(syncCam==0);
syncCam(to_exclude_frame)=syncCam(to_exclude_frame-1); 
syncCam(to_exclude_down)=syncCam(to_exclude_down-1);
syncCam(to_exclude_up)=syncCam(to_exclude_up+1);
if (~isempty(to_exclude_down) || ~isempty(to_exclude_frame))
    new_cam_file = cat(2,syncCam,read_cam(:,2:end));
    writematrix(new_cam_file,strcat(rootdir,filesep,'new_cam_metadata.csv'), 'Delimiter', ',');
end

ind_newTrial_event = find((diff([0;syncCam])~=0));
ind_newTrial_event_up = find((diff([0;syncCam])>1));
ind_newTrial_event_down = find((diff([0;syncCam])<-1));
time_newTrial_cam = read_cam(ind_newTrial_event,2);

new_trial_ind=[1;find(read_log_all(:,2)==2)];
new_reach_ind=[1;find(read_log_all(:,2)==31)];
time_newTrial_log = read_log_all(new_trial_ind,1);
time_newReach_log = read_log_all(new_reach_ind,1);

%close all

figure
plot(syncCam); hold on
plot(ind_newTrial_event,ones(size(ind_newTrial_event)).*max(syncCam),'*');
hold off

if length(time_newTrial_cam)>=length(time_newTrial_log)+2
    flag_crashed = 1;
    time_newTrial_cam_original = time_newTrial_cam;
    time_newTrial_cam = time_newTrial_cam(1:length(time_newTrial_log));
    ind_newTrial_event_original = ind_newTrial_event;
    ind_newTrial_event = ind_newTrial_event(1:length(time_newTrial_log));
    % figure
    % subplot(211), plot(diff(time_newTrial_log(2:end)));
    % subplot(212), plot(diff(ind_newTrial_event(2:end)));
end

if length(time_newTrial_log)==length(time_newTrial_cam)+1
    time_newTrial_log = time_newTrial_log(1:end-1);
end

figure
subplot(2,2,1), plot(diff(time_newTrial_log(2:end))); title('harp');
set(gca,axeOpt{:})
subplot(2,2,3), plot(diff(ind_newTrial_event(2:end))); title('cam');
set(gca,axeOpt{:})

fi=polyfit(time_newTrial_cam(~isnan(time_newTrial_log)),...
    time_newTrial_log(~isnan(time_newTrial_log)),1);
fff.p1=fi(1); fff.p2=fi(2); 
frames_timestamps = fff.p2+fff.p1*time_newTrial_cam;

% Time of harp vs time of cam
subplot(2,2,[2,4])

plot(time_newTrial_cam(2:end)-time_newTrial_cam(2),time_newTrial_log(2:end),'-', 'LineWidth', 3); hold on
plot(time_newTrial_cam(2:end)-time_newTrial_cam(2),time_newTrial_log(2:end),'.', 'MarkerSize',10); 
plot(time_newTrial_cam(2:end)-time_newTrial_cam(2), frames_timestamps(2:end), 'k-', 'LineWidth', 1);
title_str = sprintf('cam-harp fit: Cam = %.3f * harp + %.3f', fff.p1, fff.p2);
title(title_str);
hold off
xlabel('trial time on harp'); ylabel('trial time on cam');
set(gca,axeOpt{:})

set(gcf,'Position',[2309         318        1116         472],'color','w')
saveas(gcf,fullfile(out_folder,'sync_camera'),'png');



%% SAVE MAT FILE
behavior.nr_trials = nr_trials;
behavior.session_duration = session_duration;

% inputs
behavior.inputs.read_log_all = read_log_all;
behavior.inputs.timelog = timelog;
behavior.inputs.read_cam = read_cam;
%behavior.inputs.paws_all = read_paws_all;

% logs
behavior.logs.trial_available_all_ind = trial_available_all_ind;
behavior.logs.trial_init_ind = trial_init_ind;
behavior.logs.inval_push_ind = inval_push_ind;
behavior.logs.iti_pull_ind = iti_pull_ind;
behavior.logs.reached_ind = reached_ind;
behavior.logs.reached_really_ind = reached_really_ind;
behavior.logs.ITIs_start_ind = ITIs_start_ind;
behavior.logs.manual_water_ind = manual_water_ind;

% sync
behavior.sync.time_newTrial_log = time_newTrial_log;
behavior.sync.time_newTrial_cam = time_newTrial_cam;

behavior.pull_rates.k = k;
behavior.pull_rates.kr = kr;
behavior.pull_rates.time_axis = time_axis;
behavior.pull_rates.time_axis_reach = time_axis_reach;
behavior.pull_rates.pull_rates_first = pull_rates_first;
behavior.pull_rates.pull_rates_every = pull_rates_every;
behavior.pull_rates.pull_rates_every_noClean = pull_rates_every_noClean;
behavior.pull_rates.bin_counts_every = bin_counts_every;
behavior.pull_rates.bin_counts_first = bin_counts_first;
behavior.pull_rates.bin_counts_every_noClean = bin_counts_every_noClean;

save(fullfile(var_folder,'log_behavior.mat'),'behavior',...
    'pulls_timeto','pull_rates_first','pull_rates_every',...
    'k','kr','time_axis','time_axis_reach',...
    'pull_rates_every_noClean','reach_rates');



% ---------------------------------------------------------------
%% UTILS

function read_camera = extract_cam_meta(files_cam)

% Read the table
cam_Table = readtable(char(files_cam), 'ReadVariableNames', false, 'Delimiter', ',');

col1 = cam_Table.Var1;
col2 = cam_Table.Var2;
col3 = cam_Table.Var3;

if width(cam_Table) >= 4
    % Extract the timestamp column and convert it to seconds starting from 0
    if isdatetime(cam_Table.Var4)
        dt = cam_Table.Var4;
    else
        dt = datetime(cam_Table.Var4, 'InputFormat', 'yyyy-MM-dd''T''HH:mm:ss.SSSSSSSXXX', 'TimeZone', 'UTC');
    end
    time_in_seconds = seconds(dt - dt(1));

    % Combine into a final, clean 3-column numeric matrix
    read_camera = [col1, col2, col3, time_in_seconds];

else
    read_camera = [col1, col2, col3];
end
end


function actual_Temp = extract_actual_temp(files_tempTec)
% Read the table
Temp_Tec_Table = readtable(char(files_tempTec), 'ReadVariableNames', false, 'Delimiter', ',');

col1 = Temp_Tec_Table.Var1;
col2 = Temp_Tec_Table.Var2;

% Extract the timestamp column and convert it to seconds starting from 0
if isdatetime(Temp_Tec_Table.Var3)
    dt = Temp_TecBG_Table.Var3;
else
    dt = datetime(Temp_Tec_Table.Var3, 'InputFormat', 'yyyy-MM-dd''T''HH:mm:ss.SSSSSSSXXX', 'TimeZone', 'UTC');
end
time_in_seconds = seconds(dt - dt(1));

% Combine into a final, clean 3-column numeric matrix
actual_Temp = [col1, col2, time_in_seconds];
end


function timestp_block = find_block_timestamp(actual_Temp,target_temp)

is_temp = actual_Temp(:, 2) > target_temp(1) & ...
    actual_Temp(:, 2) < target_temp(2);
starts = find(diff([0; is_temp]) == 1);
ends = find(diff([is_temp; 0]) == -1);
valid = (ends - starts + 1) > 100;

first_timestamps = actual_Temp(starts(valid), 1);
last_timestamps = actual_Temp(ends(valid), 1);

timestp_block=[first_timestamps last_timestamps];
end



