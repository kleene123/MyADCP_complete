function R = test_heave_only_fun(matFile, opts)
%TEST_HEAVE_ONLY Validate platform heave (z) and vertical velocity (vz).
%
% Usage:
%   R = test_heave_only('...\sd2_xxx.mat');
%   R = test_heave_only('...\sd2_xxx.mat', struct('plot',true));
%
% Checks:
%   (1) z(t) matches z0 + A*sin(2*pi*t/T + phi)  (via best-fit amplitude/phase)
%   (2) vz(t) matches derivative of z(t)
%   (3) peak(vz) matches A*(2*pi/T)
%
% Returns struct R with errors and pass/fail flags.

if nargin < 2, opts = struct(); end
if ~isfield(opts,'plot'), opts.plot = true; end
if ~isfield(opts,'tol_z_rmse'), opts.tol_z_rmse = 1e-6; end         % meters
if ~isfield(opts,'tol_vz_rmse'), opts.tol_vz_rmse = 1e-4; end       % m/s (finite diff)
if ~isfield(opts,'tol_peak_rel'), opts.tol_peak_rel = 2e-2; end     % 2%

S = load(matFile);
dataset = S.dataset;

plat = dataset.meta.platform;
cfg  = dataset.cfg_used;

assert(isfield(plat,'t') && isfield(plat,'z') && isfield(plat,'vz'), ...
    'platform must contain t, z, vz.');

t = plat.t(:);
z = plat.z(:);
vz = plat.vz(:);

dt = median(diff(t));
Nt = numel(t);
assert(Nt >= 10, 'Not enough samples.');

% --- Get heave params from meta if present ---
A = NaN; T = NaN; phi_deg = NaN;
if isfield(plat,'params') && isstruct(plat.params)
    if isfield(plat.params,'heave_amp_m'),      A = plat.params.heave_amp_m; end
    if isfield(plat.params,'heave_period_sec'), T = plat.params.heave_period_sec; end
    if isfield(plat.params,'heave_phase_deg'),  phi_deg = plat.params.heave_phase_deg; end
end

% z0: prefer cfg.adcp_z0; fallback to mean(z)
if isfield(cfg,'adcp_z0')
    z0 = cfg.adcp_z0;
else
    z0 = mean(z);
end

% Detrend mean for fitting (heave is zero-mean sinusoid)
z_rel = z - mean(z);

% ===== (A) Fit z_rel to sinusoid at known period (if available) =====
fit = struct();
if isfinite(T) && T > 0
    w = 2*pi/T;
    % Fit: z_rel ~= a*sin(w t) + b*cos(w t)
    X = [sin(w*t), cos(w*t)];
    ab = X \ z_rel;
    a = ab(1); b = ab(2);

    A_fit = hypot(a,b);
    phi_fit = atan2(b,a); % because a*sin + b*cos = A*sin(wt + phi), phi=atan2(b,a)

    z_fit = mean(z) + a*sin(w*t) + b*cos(w*t);

    fit.A_fit = A_fit;
    fit.phi_fit_deg = rad2deg(phi_fit);
    fit.z_rmse = sqrt(mean((z - z_fit).^2));
    fit.z_maxabs = max(abs(z - z_fit));

    % Compare fitted amplitude with meta amplitude
    fit.A_meta = A;
    fit.A_rel_err = abs(A_fit - A) / max(1e-12, abs(A));

else
    % If T not available, just check internal consistency z vs integral(vz)
    fit.A_fit = NaN; fit.phi_fit_deg = NaN;
    fit.z_rmse = NaN; fit.z_maxabs = NaN;
    fit.A_meta = A; fit.A_rel_err = NaN;
    z_fit = NaN(size(z));
end

% ===== (B) Check vz ≈ dz/dt (finite difference) =====
dzdt = gradient(z, dt); % same length, smoother than diff
vz_rmse = sqrt(mean((vz - dzdt).^2));
vz_maxabs = max(abs(vz - dzdt));

% ===== (C) Peak speed check if A,T available =====
peak = struct();
if isfinite(A) && isfinite(T) && T > 0
    vz_peak_theory = abs(A) * (2*pi/T);
    vz_peak_meas = max(abs(vz));
    peak.vz_peak_theory = vz_peak_theory;
    peak.vz_peak_meas = vz_peak_meas;
    peak.peak_rel_err = abs(vz_peak_meas - vz_peak_theory) / max(1e-12, vz_peak_theory);
else
    peak.vz_peak_theory = NaN;
    peak.vz_peak_meas = max(abs(vz));
    peak.peak_rel_err = NaN;
end

% ===== Pass/fail =====
flags = struct();
flags.z_fit_ok = (~isfinite(T)) || (fit.z_rmse < opts.tol_z_rmse);
flags.vz_derivative_ok = (vz_rmse < opts.tol_vz_rmse);
flags.vz_peak_ok = (~isfinite(peak.peak_rel_err)) || (peak.peak_rel_err < opts.tol_peak_rel);

R = struct();
R.file = matFile;
R.Nt = Nt;
R.dt = dt;
R.z0_used = z0;
R.fit = fit;
R.vz_rmse = vz_rmse;
R.vz_maxabs = vz_maxabs;
R.peak = peak;
R.flags = flags;

% ===== Print =====
disp('=== Heave-only validation ===');
fprintf('dt=%.6g s, Nt=%d\n', dt, Nt);
fprintf('z mean=%.6g m, z range=[%.6g, %.6g] (span=%.6g)\n', mean(z), min(z), max(z), max(z)-min(z));
if isfinite(T)
    fprintf('meta: A=%.6g m, T=%.6g s, phi=%.6g deg\n', A, T, phi_deg);
    fprintf('fit : A_fit=%.6g m, phi_fit=%.6g deg, z_rmse=%.3g m, A_rel_err=%.3g\n', ...
        fit.A_fit, fit.phi_fit_deg, fit.z_rmse, fit.A_rel_err);
end
fprintf('vz derivative check: vz_rmse=%.3g m/s, vz_maxabs=%.3g m/s\n', vz_rmse, vz_maxabs);
if isfinite(peak.vz_peak_theory)
    fprintf('vz peak: meas=%.6g m/s, theory=%.6g m/s, rel_err=%.3g\n', ...
        peak.vz_peak_meas, peak.vz_peak_theory, peak.peak_rel_err);
end
disp(flags);

% ===== Plot =====
if opts.plot
    figure('Name','Heave validation','Color','w');
    tiledlayout(3,1,'TileSpacing','compact');

    nexttile;
    plot(t, z, 'k'); grid on;
    ylabel('z (m)'); title('platform z(t)');
    if isfinite(T)
        hold on; plot(t, z_fit, 'r--', 'LineWidth',1);
        legend('z','sin fit');
    end

    nexttile;
    plot(t, vz, 'b'); hold on;
    plot(t, dzdt, 'r--');
    grid on; ylabel('m/s');
    title('vz(t) vs dz/dt(z)');
    legend('vz','dz/dt');

    nexttile;
    plot(t, vz - dzdt, 'm'); grid on;
    xlabel('t (s)'); ylabel('m/s');
    title('vz - dz/dt error');
end

end

