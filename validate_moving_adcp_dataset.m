function report = validate_moving_adcp_dataset(matFile, opts)
%VALIDATE_MOVING_ADCP_DATASET Validate moving-platform ADCP synthetic data.
%
% Usage:
%   report = validate_moving_adcp_dataset('...\sd2_xxx.mat');
%   report = validate_moving_adcp_dataset('...\sd2_xxx.mat', struct('plot',true));
%
% This script validates:
%   A) bias closure per-time-step (bin-mean radial vs -beam·v)
%   B) error correlation with roll/pitch/yaw
%   C) degeneracy test moving_full with zero attitude/heave vs auv_const_vel (needs regeneration)
%   D) optional zero-water test (requires generator debug switch; see notes)
%
% Output report fields:
%   report.perBeam.mean_err, rms_err, max_abs_err
%   report.perBeam.mean_pred, mean_meas
%   report.flags.*

if nargin < 2, opts = struct(); end
if ~isfield(opts,'plot'), opts.plot = true; end
if ~isfield(opts,'doDegeneracyTest'), opts.doDegeneracyTest = false; end
if ~isfield(opts,'degeneracySeed'), opts.degeneracySeed = 123456; end

S = load(matFile);
assert(isfield(S,'dataset'), 'MAT file does not contain struct "dataset".');

dataset = S.dataset;
rad = dataset.adcp_radial;              % [4 x nBins x Nt]
plat = dataset.meta.platform;
cfg  = dataset.cfg_used;

assert(ndims(rad)==3 && size(rad,1)==4, 'adcp_radial should be [4 x nBins x Nt].');

Nt = size(rad,3);
nBins = size(rad,2);

% Beam geometry in body frame (repo function)
[beam_vec_body, ~] = make_4beam_geometry(cfg);

% Time
if isfield(plat,'t') && ~isempty(plat.t)
    t = plat.t(:)'; 
else
    t = 0:(Nt-1);
end

% Platform fields (allow scalar or vector)
roll  = get_field_or_default(plat, 'roll_deg',  zeros(1,Nt));
pitch = get_field_or_default(plat, 'pitch_deg', zeros(1,Nt));
yaw   = get_field_or_default(plat, 'yaw_deg',   zeros(1,Nt));

vx = expand_to_length(get_field_or_default(plat, 'vx', 0), Nt);
vy = expand_to_length(get_field_or_default(plat, 'vy', 0), Nt);
vz = expand_to_length(get_field_or_default(plat, 'vz', 0), Nt);

% ===== Test A: per-time-step bias closure (bin mean) =====
pred = zeros(4,Nt);
for it = 1:Nt
    R = rpy_to_rotmat(roll(it), pitch(it), yaw(it));      % body->ENU
    beam_vec = (R * beam_vec_body')';                     % [4 x 3] in ENU
    v = [vx(it), vy(it), vz(it)];
    for b = 1:4
        pred(b,it) = -dot(beam_vec(b,:), v);              % predicted platform bias
    end
end

meas_bt = squeeze(mean(rad, 2));                          % [4 x Nt] bin-mean
err = meas_bt - pred;

perBeam.mean_err     = mean(err,2);
perBeam.rms_err      = sqrt(mean(err.^2,2));
perBeam.max_abs_err  = max(abs(err),[],2);

perBeam.mean_pred = mean(pred,2);
perBeam.mean_meas = mean(meas_bt,2);

report = struct();
report.file = matFile;
report.Nt = Nt;
report.nBins = nBins;
report.perBeam = perBeam;

% Simple flags (tunable)
report.flags = struct();
report.flags.biasClosure_ok = all(perBeam.rms_err < 5e-3);      % 5 mm/s RMS threshold (adjust)
report.flags.largeBeam2     = abs(perBeam.mean_err(2)) > 1e-3;  % your observed symptom
report.flags.hasAttitude    = isfield(plat,'roll_deg') && isfield(plat,'pitch_deg') && isfield(plat,'yaw_deg');

% Print summary
disp('=== Bias closure (bin-mean) summary ===');
T = table((1:4)', perBeam.mean_pred, perBeam.mean_meas, perBeam.mean_err, perBeam.rms_err, perBeam.max_abs_err, ...
    'VariableNames', {'beam','mean_pred','mean_meas','mean_err','rms_err','max_abs_err'});
disp(T);

% ===== Test B: diagnose whether error correlates with attitude =====
% If there is a systematic sign/axis issue, err(t) often correlates with roll/pitch/yaw.
corrs = zeros(4,3);
for b = 1:4
    corrs(b,1) = corr(err(b,:)', roll(:),  'Rows','complete');
    corrs(b,2) = corr(err(b,:)', pitch(:), 'Rows','complete');
    corrs(b,3) = corr(err(b,:)', yaw(:),   'Rows','complete');
end
report.perBeam.corr_err_with_rpy = corrs;
disp('=== Corr(err, [roll pitch yaw]) ===');
disp(array2table(corrs, 'VariableNames', {'corr_roll','corr_pitch','corr_yaw'}, ...
    'RowNames', compose('beam%d',1:4)));

if opts.plot
    figure('Name','Bias closure diagnostics','Color','w');
    tiledlayout(4,2,'TileSpacing','compact');

    for b = 1:4
        nexttile; 
        plot(t, meas_bt(b,:), 'k-', 'LineWidth',1); hold on;
        plot(t, pred(b,:), 'r--', 'LineWidth',1);
        grid on; xlabel('t'); ylabel('m/s');
        title(sprintf('Beam %d: meas(bin-mean) vs pred', b));
        legend('meas','pred');

        nexttile;
        plot(t, err(b,:), 'b-'); grid on;
        xlabel('t'); ylabel('m/s');
        title(sprintf('Beam %d: err = meas - pred', b));
    end

    figure('Name','Attitude & error (beam2)','Color','w');
    tiledlayout(4,1,'TileSpacing','compact');
    nexttile; plot(t, roll,'k');  grid on; title('roll (deg)');  ylabel('deg');
    nexttile; plot(t, pitch,'k'); grid on; title('pitch (deg)'); ylabel('deg');
    nexttile; plot(t, yaw,'k');   grid on; title('yaw (deg)');   ylabel('deg');
    nexttile; plot(t, err(2,:),'b'); grid on; title('beam2 error'); ylabel('m/s'); xlabel('t');
end

% ===== Test C: degeneracy test (optional) =====
% This regenerates two short samples and checks equality:
%   (1) auv_const_vel
%   (2) moving_full with roll/pitch/yaw/heave all disabled
%
% It requires that you can call synthesize_adcp_sd2_dataset and that cfg has required fields.
if opts.doDegeneracyTest
    report.degeneracy = run_degeneracy_test(cfg, opts.degeneracySeed);
end

end

% ------------------ helpers ------------------

function out = expand_to_length(val, Nt)
if isscalar(val), out = repmat(val,1,Nt);
else, out = val(:)'; end
end

function v = get_field_or_default(s, field, defaultVal)
if isfield(s, field) && ~isempty(s.(field))
    v = s.(field);
else
    v = defaultVal;
end
end

function deg = wrap180(deg)
deg = mod(deg+180,360)-180;
end

function out = run_degeneracy_test(cfg_template, seed)
% Regenerate with fixed seed and compare two modes.

cfgA = cfg_template;
cfgA.verbose = false;
cfgA.use_sd2 = false;
cfgA.phase_seed = seed;

% ensure time vector exists
assert(isfield(cfgA,'t') && ~isempty(cfgA.t), 'cfg.t must exist.');

% ---- Case A: auv_const_vel ----
cfgA.platform_mode = 'auv_const_vel';
cfgA.auv_speed = 1.2;
cfgA.auv_dir_deg = 30;
outA = synthesize_adcp_sd2_dataset(cfgA);

% ---- Case B: moving_full but disabled attitude/heave ----
cfgB = cfg_template;
cfgB.verbose = false;
cfgB.use_sd2 = false;
cfgB.phase_seed = seed;

cfgB.platform_mode = 'moving_full';
cfgB.platform = struct();
cfgB.platform.speed_mps = cfgA.auv_speed;
cfgB.platform.dir_deg   = cfgA.auv_dir_deg;

cfgB.platform.roll_amp_deg = 0;
cfgB.platform.pitch_amp_deg = 0;

cfgB.platform.yaw_rate_deg_s = 0;
cfgB.platform.yaw_amp_deg = 0;
cfgB.platform.yaw_period_sec = 60;
cfgB.platform.yaw_phase_deg = 0;
cfgB.platform.yaw0_deg = cfgA.auv_dir_deg;

cfgB.platform.heave_amp_m = 0;

outB = synthesize_adcp_sd2_dataset(cfgB);

radA = outA.adcp.radial4;
radB = outB.adcp.radial4;

diff = double(radB) - double(radA);

out = struct();
out.max_abs_diff = max(abs(diff),[],'all');
out.rms_diff = sqrt(mean(diff(:).^2));
out.pass = out.max_abs_diff < 1e-5; % strict; relax if needed

disp('=== Degeneracy test (moving_full disabled vs auv_const_vel) ===');
disp(out);

end


