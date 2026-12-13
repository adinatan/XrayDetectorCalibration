function out = cif2powder_CM(cifFile, EkeV, opts)
% This function reads a crystal structure from a CIF file and simulates
% its powder diffraction pattern for a chosen X-ray photon energy.
%
% It computes:
%   1) the discrete Bragg reflections ("stick pattern")
%   2) a broadened powder profile vs 2theta
%   3) a broadened powder profile vs Q
%
% The code is organized so that most physical corrections and profile
% choices can be turned on or off through the "opts" structure.
%
% Physical idea
% -------------
% A powder pattern is the orientational average of diffraction from many
% crystallites with random orientations.
%
% For each allowed reflection (h,k,l), the code:
%   - computes the d spacing from the unit cell metric
%   - computes the Bragg angle from the wavelength
%   - computes the structure factor F(hkl)
%   - forms an intensity proportional to abs(F)^2
%   - optionally applies standard diffraction corrections
%   - broadens the discrete lines into a continuous profile
%
% Peak positions are determined mainly by the lattice geometry.
% Peak intensities depend on the atomic scattering factors, occupancies,
% thermal motion, and the optional diffraction corrections.
%
%
% Inputs
% ------
% cifFile - Path to the CIF file containing the crystal structure.
%
% EkeV - X-ray photon energy in keV.
%
% opts - structure containing optional settings. Missing fields are filled
%        automatically with defaults. (see more later)
%
%
% Output
% ------
% out - structure containing the parsed crystal information, raw reflection
%        list, merged powder lines, and broadened profiles.
%
%   out.lambda_A - wavelength in Angstrom.
%   out.energy_keV - photon energy in keV.
%   out.cell - unit cell information read from the CIF.
%   out.atomsExpanded - atomic positions after expansion of the asymmetric
%                       unit by the CIF symmetry operations.
%   out.linesRaw - all enumerated reflections before powder-line merging.
%   out.linesMerged - powder lines merged by nearly equal Q.
%   out.tthGrid_deg - 2theta grid in degrees.
%   out.tthProfile -  simulated broadened intensity on the 2theta grid.
%   out.tthProfileNorm - same profile, normalized to max = 1.
%   out.qGrid_Ainv - q grid in A^-1.
%   out.qProfile - simulated broadened intensity on the Q grid.
%   out.qProfileNorm - same profile, normalized to max = 1.
%
% Coordinate and scattering conventions
% -------------------------------------
% Fractional coordinates from the CIF are used for the structure factor.
% Reciprocal-space convention:
%   Q = 4*pi*sin(theta)/lambda = 2*pi/d
% where:
%   theta   = Bragg angle
%   2theta  = diffraction angle
%   lambda  = wavelength
%   d       = lattice plane spacing
%
% -------------------------------------------------------------------------
% OPTIONS IN "opts"
% -------------------------------------------------------------------------
%
% The options are grouped into:
%
%   opts.twoThetaGrid_deg
%   opts.qGrid_Ainv
%   opts.corrections
%   opts.profile
%
%
% 1) Grid options
% -------------------------------------------------------------------------
%
% opts.twoThetaGrid_deg - vector for the output 2theta grid (degrees).
%   Only affects the sampled broadened profile, doesnt change Bragg peaks.
%
% opts.qGrid_Ainv - vector specifying the output Q grid in A^-1.
%                   only affect the sampling of the final profile.
%
% opts.mergeQtol_Ainv - tolerance in q used to merge reflections into powder lines.
%   Several reflections may land at the same or nearly the same powder
%   position. After computing all raw reflections, the code groups lines
%   whose Q values are equal within this tolerance.
%   If too small, reflections that should merge may remain split numerically.
%   If too large, nearby but distinct lines may merge incorrectly.
%
% opts.hklMax - optional manual control over the HKL search limits.
%   if left empty, the code builds a conservative rectangular search box in
%   HKL and then keeps only reflections satisfying the metric condition.
%   This parameter is mainly for debugging, speed control, or unusual cases.
%   Accepted forms: scalar    -> use same max for h, k, l
%                   3-vector  -> [hMax kMax lMax]
%
% opts.verbose - logical flag controlling warning and diagnostic messages.
%
%
% 2) Intensity correction options
% -------------------------------------------------------------------------
% opts.corrections.useOccupancy - if true, multiply each atomic contribution
%   by the site occupancy read from the CIF. Physical meaning: a partially
%   occupied site contributes less scattering than a fully occupied site.
%   If false, all occupancies are treated as 1.
%
% opts.corrections.useDebyeWaller - if true, use isotropic thermal motion
%      through the Debye-Waller factor. The code uses Biso from the CIF, or
%       converts Uiso to Biso when needed. The factor is exp(-B*s^2) where:
%       s = sin(theta)/lambda = Q/(4*pi)
%       capturing thermal motion reduces coherent Bragg intensity for
%       larger Q. If false, all B values are set to zero.
%
% opts.corrections.useLorentz - if true, apply the Lorentz correction:
%                                           1 / (sin(theta)^2 * cos(theta))
%   this changes relative intensities across angle.
%
% opts.corrections.usePolarization - if true, apply a standard unpolarized
% polarization factor: (1 + cos(2theta)^2) / 2 as the scattered intensity
% depends on polarization geometry.
%
% opts.corrections.useAnomalous - controls whether anomalous corrections are included.
%       if false   -> do not use anomalous corrections
%       if true    -> use anomalous corrections if anomalousFcn is supplied
%       if 'auto'  -> warn if the energy appears near an absorption edge
% as near an absorption edge, the atomic form factor becomes:
%                                              f = f0(Q) + fp(E) + i*fpp(E)
%
% opts.corrections.anomalousFcn
%   optional function handle returning [fp, fpp] for a given element and
%   energy:  [fp, fpp] = anomalousFcn(elemSymbol, EkeV)
%
% opts.corrections.nearEdgeWindow_keV - energy window used only for
%                        utomatic warning logic when useAnomalous = 'auto'.
%
%
% 3) Peak-profile options
% -------------------------------------------------------------------------
%
% opts.profile.widthModel - controls how the peak width depends on angle.
%       if 'fixed' all peaks have the same FWHM in 2theta
%          'caglioti' width depends on angle through the Caglioti equation
%
% opts.profile.shape - controls the functional form of the broadened line.
%       'gaussian' for symmetric Gaussian line shape
%       'pvoigt' for pseudo-Voigt (weighted sum of Gaussian & Lorentzian)
%
% opts.profile.fixedFWHM_deg - used only when widthModel = 'fixed'.
%   for the full width at half maximum (FWHM) of every peak in 2theta.
%
% opts.profile.U - broadening that grows like tan(theta)^2
% opts.profile.V - intermediate linear tan(theta) term
% opts.profile.W - constant baseline broadening
%      U/V/W Used only when widthModel = 'caglioti', these are the Caglioti
%      parameters in: FWHM(2theta)^2 = U*tan(theta)^2 + V*tan(theta) + W
%      where theta is the Bragg angle and FWHM is in degrees of 2theta.
%      These are empirical instrumental-profile parameters.
%
%
% opts.profile.useSize - if true, add crystallite-size broadening.
% opts.profile.size_A - effective crystallite size in Ang, when useSize=true.
%
% opts.profile.shapeK - Scherrer shape factor used in size broadening.
%                      adds a Scherrer-like contribution:
%                                     beta_size ~ K*lambda / (L*cos(theta))
%
% opts.profile.useStrain - if true, add microstrain broadening.
% opts.profile.microstrain - RMS microstrain used when useStrain = true.
% opts.profile.eta - Pseudo-Voigt mixing parameter, used when 'pvoigt' used.
%   eta = 0 pure Gaussian, eta = 1 pure Lorentzian
%
%
% Notes for new users
% -------------------
% 1) Peak positions vs intensities - the lattice controls peak positions.
%    The scattering factors and correction choices mainly control intensities.
%
% 2) Q pattern vs 2theta pattern - the Q positions of reflections are
%    determined by the crystal structure. The 2theta positions depend on
%    wavelength (hence photon energy EkeV).
%
% 3) Defaults are practical starting points - the default width and profile
%    values are not guaranteed to represent your experimental data.
%
% 4) If you care about a realistic simulation near an absorption edge
%    supply a real anomalous correction function for fp(E) and fpp(E).

% Example - copy, uncomment and run to see how it behaves:
% -------------------
% opts = struct;
% opts.twoThetaGrid_deg = 0.1:0.02:90;
% opts.profile.widthModel = 'caglioti';
% opts.profile.shape = 'pvoigt';
% opts.profile.U = 0.002;
% opts.profile.V = 0;
% opts.profile.W = 0.003;
% opts.profile.eta = 0.35;
% opts.corrections.useLorentz = true;
% opts.corrections.usePolarization = false;
%
% out = cif2powder_CM('1000057.cif', 20, opts); % for LaB6
%
% figure('Color','w');
% tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
%
% nexttile
% plot(out.tthGrid_deg, out.tthProfileNorm, 'k-', 'LineWidth', 1.3); hold on
% stem(out.linesMerged.twoTheta_deg, ...
%      out.linesMerged.I./max(out.linesMerged.I), ...
%      'r.', 'MarkerSize', 8)
% xlabel('2theta (deg)')
% ylabel('Normalized intensity')
% title('Powder diffraction profile vs 2theta')
% box on
% xlim([min(out.tthGrid_deg) max(out.tthGrid_deg)])
%
% nexttile
% plot(out.qGrid_Ainv, out.qProfileNorm, 'k-', 'LineWidth', 1.3); hold on
% stem(out.linesMerged.Q_Ainv, ...
%      out.linesMerged.I./max(out.linesMerged.I), ...
%      'r.', 'MarkerSize', 8)
% xlabel('Q (A^-1)')
% ylabel('Normalized intensity')
% title('Powder diffraction profile vs Q')
% box on
% xlim([min(out.qGrid_Ainv) max(out.qGrid_Ainv)])
%
%--------------------------------------------------------------------------%
%   Ver 1.3 (2022-03-12)
%   Adi Natan (natan@stanford.edu)
%--------------------------------------------------------------------------
%
% actual code starts here:


% Fill missing options with defaults.
if nargin < 3 || isempty(opts)
    opts = struct;
end
opts = set_default_opts_local(opts);

% Convert photon energy in keV to wavelength in Angstrom.
lambda_A = 12.398419843320026 / EkeV;

% Read the CIF and expand the asymmetric unit using symmetry.
cif = read_cif_basic_local(cifFile);
atoms = expand_asymmetric_unit_local(cif);

% Build the direct-space metric tensor and its inverse.
% The inverse metric is used to compute d spacings from HKL.
G = cell_metric_local(cif.a, cif.b, cif.c, cif.alpha, cif.beta, cif.gamma);
Gstar = inv(G);

% Resolve the requested output grids and determine the largest Q that
% must be represented.
[twoThetaGrid_deg, qGrid_Ainv, qMaxWanted] = resolve_grids_local(lambda_A, opts);

% The minimum d spacing needed is set by the largest desired Q:
%   Q = 2*pi/d  ->  d = 2*pi/Q
dMin = 2*pi / qMaxWanted;

% Choose a conservative HKL search box.
[hMax, kMax, lMax] = choose_hkl_box_local(Gstar, dMin, opts);

% Enumerate all HKL values in the search box.
[H,K,L] = ndgrid(-hMax:hMax, -kMax:kMax, -lMax:lMax);
H = H(:);
K = K(:);
L = L(:);

% Remove the forbidden zero reflection.
keep = ~(H == 0 & K == 0 & L == 0);
H = H(keep);
K = K(keep);
L = L(keep);

% Use the reciprocal-space metric to compute d spacings.
% For each HKL:
%   1/d^2 = [h k l] * Gstar * [h k l]'
HKL = [H K L];
invd2 = sum((HKL * Gstar) .* HKL, 2);
d_A = 1 ./ sqrt(invd2);

% Convert d spacing to Q.
Q_Ainv = 2*pi ./ d_A;

% Bragg condition:
%   sin(theta) = lambda / (2d)
% Only reflections with sin(theta) <= 1 are physically accessible.
arg = lambda_A ./ (2*d_A);

valid = (arg <= 1 + 1e-12) & ...
    (Q_Ainv >= min(qGrid_Ainv) - 1e-12) & ...
    (Q_Ainv <= qMaxWanted + 1e-12);

H = H(valid);
K = K(valid);
L = L(valid);
d_A = d_A(valid);
Q_Ainv = Q_Ainv(valid);
arg = arg(valid);

% Guard against tiny numerical overshoot above 1.
arg(arg > 1) = 1;

% Convert Bragg angle theta to diffraction angle 2theta.
twoTheta_deg = 2 * asind(arg);

nRef = numel(Q_Ainv);

% ---------------------------------------------------------------------
% Prepare atomic information for the structure-factor calculation.
% ---------------------------------------------------------------------
xyz = [atoms.x(:), atoms.y(:), atoms.z(:)];

if opts.corrections.useOccupancy
    occ = atoms.occ(:);
else
    occ = ones(size(atoms.occ(:)));
end

if opts.corrections.useDebyeWaller
    Biso = atoms.Biso(:);
else
    Biso = zeros(size(atoms.Biso(:)));
end

atomType = atoms.type(:);
[typeList, ~, typeID] = unique(atomType);

% Cache the CM coefficient record for each unique atom type so we do
% not repeat the lookup for every reflection and every atom.
cmCache = cell(numel(typeList), 1);
neutralList = cell(numel(typeList), 1);
Zlist = zeros(numel(typeList), 1);

for it = 1:numel(typeList)
    [cmCache{it}, neutralList{it}, Zlist(it)] = get_cm_record_local(typeList{it});
end

% Allocate structure factors and intensities.
Iraw = zeros(nRef, 1);
Fraw = zeros(nRef, 1);

nearEdgeWarned = false;

% ---------------------------------------------------------------------
% Main reflection loop: compute F(hkl) and |F(hkl)|^2
% ---------------------------------------------------------------------
for ii = 1:nRef
    h = H(ii);
    k = K(ii);
    l = L(ii);

    % Reduced scattering variable:
    %   s = sin(theta)/lambda = Q/(4*pi)
    s = Q_Ainv(ii) / (4*pi);

    % Complex phase factor from atomic positions.
    phase = exp(2*pi*1i*(h*xyz(:,1) + k*xyz(:,2) + l*xyz(:,3)));

    % Isotropic Debye-Waller factor.
    DW = exp(-Biso * s.^2);

    % Build the atomic form factor for every atom.
    % Base form:
    %   f = f0(Q)
    %
    % Optional near-edge form:
    %   f = f0(Q) + fp(E) + i*fpp(E)
    fj = zeros(size(occ));

    for it = 1:numel(typeList)
        idx = (typeID == it);

        % Non-dispersive X-ray form factor from CM coefficients.
        f0 = eval_cm_f0_local(cmCache{it}, s);

        fp = 0;
        fpp = 0;

        % Handle anomalous corrections if requested.
        if is_anomalous_enabled_local(opts.corrections.useAnomalous)
            if ~isempty(opts.corrections.anomalousFcn)
                [fp, fpp] = opts.corrections.anomalousFcn(neutralList{it}, EkeV);
            elseif strcmpi(opts.corrections.useAnomalous, 'auto')
                if is_near_edge_local(neutralList{it}, EkeV, opts.corrections.nearEdgeWindow_keV)
                    if opts.verbose && ~nearEdgeWarned
                        warning('cif2powder_CM:NearEdgeNoAnomalous', ...
                            'Photon energy appears near an absorption edge for at least one element, but no anomalous function was supplied. Using fp = 0 and fpp = 0.');
                        nearEdgeWarned = true;
                    end
                end
            end
        end

        fj(idx) = f0 + fp + 1i*fpp;
    end

    % Structure factor:
    %   F(hkl) = sum_j occ_j * DW_j * f_j * exp(phase_j)
    Fhkl = sum(occ .* DW .* fj .* phase);

    Fraw(ii) = Fhkl;
    Iraw(ii) = abs(Fhkl).^2;
end

% ---------------------------------------------------------------------
% Optional diffraction corrections applied to intensity.
% ---------------------------------------------------------------------
corrFactor = ones(size(Iraw));
theta_deg = twoTheta_deg / 2;

if opts.corrections.useLorentz
    corrFactor = corrFactor .* ...
        (1 ./ max(sind(theta_deg).^2 .* cosd(theta_deg), eps));
end

if opts.corrections.usePolarization
    corrFactor = corrFactor .* ((1 + cosd(twoTheta_deg).^2) / 2);
end

Icorr = Iraw .* corrFactor;

% ---------------------------------------------------------------------
% Merge nearly degenerate powder lines by Q.
% ---------------------------------------------------------------------
qTol = max(opts.mergeQtol_Ainv, 1e-6);
qKey = round(Q_Ainv / qTol);

[uKey, ~, ic] = unique(qKey); %#ok<ASGLU>
nLines = numel(uKey);

lineQ = accumarray(ic, Q_Ainv, [nLines 1], @mean);
lineTTH = accumarray(ic, twoTheta_deg, [nLines 1], @mean);
lineD = accumarray(ic, d_A, [nLines 1], @mean);
lineI = accumarray(ic, Icorr, [nLines 1], @sum);
lineMult = accumarray(ic, 1, [nLines 1], @sum);

hklRep = cell(nLines,1);
fwhmTTH_deg = zeros(nLines,1);
fwhmQ_Ainv = zeros(nLines,1);

% For each merged line, choose one representative HKL label and compute
% the local width for profile generation.
for jj = 1:nLines
    idx = find(ic == jj);
    [~, imax] = max(Icorr(idx));
    kk = idx(imax);

    hklRep{jj} = sprintf('(%d %d %d)', H(kk), K(kk), L(kk));

    fwhmTTH_deg(jj) = local_fwhm_tth_deg_local(lineTTH(jj), lambda_A, opts.profile);
    fwhmQ_Ainv(jj) = tth_fwhm_to_q_fwhm_local(lineTTH(jj), fwhmTTH_deg(jj), lambda_A);
end

% Sort merged lines by Q.
[lineQ, ord] = sort(lineQ);
lineTTH = lineTTH(ord);
lineD = lineD(ord);
lineI = lineI(ord);
lineMult = lineMult(ord);
hklRep = hklRep(ord);
fwhmTTH_deg = fwhmTTH_deg(ord);
fwhmQ_Ainv = fwhmQ_Ainv(ord);

% ---------------------------------------------------------------------
% Build the final broadened profiles.
% ---------------------------------------------------------------------
tthProfile = build_profile_variable_width_local( ...
    twoThetaGrid_deg(:), lineTTH, lineI, fwhmTTH_deg, opts.profile);

qProfile = build_profile_variable_width_local( ...
    qGrid_Ainv(:), lineQ, lineI, fwhmQ_Ainv, opts.profile);

% ---------------------------------------------------------------------
% Pack output.
% ---------------------------------------------------------------------
out = struct;
out.lambda_A = lambda_A;
out.energy_keV = EkeV;
out.options = opts;
out.cell = rmfield(cif, {'symops','atom'});
out.atomsExpanded = atoms;

out.linesRaw = struct;
out.linesRaw.h = H;
out.linesRaw.k = K;
out.linesRaw.l = L;
out.linesRaw.d_A = d_A;
out.linesRaw.Q_Ainv = Q_Ainv;
out.linesRaw.twoTheta_deg = twoTheta_deg;
out.linesRaw.F = Fraw;
out.linesRaw.I = Icorr;

out.linesMerged = struct;
out.linesMerged.hkl_rep = hklRep;
out.linesMerged.d_A = lineD;
out.linesMerged.Q_Ainv = lineQ;
out.linesMerged.twoTheta_deg = lineTTH;
out.linesMerged.I = lineI;
out.linesMerged.multiplicity = lineMult;
out.linesMerged.fwhmTwoTheta_deg = fwhmTTH_deg;
out.linesMerged.fwhmQ_Ainv = fwhmQ_Ainv;

out.tthGrid_deg = twoThetaGrid_deg(:);
out.tthProfile = tthProfile(:);
out.tthProfileNorm = tthProfile(:) / max(tthProfile(:) + eps);

out.qGrid_Ainv = qGrid_Ainv(:);
out.qProfile = qProfile(:);
out.qProfileNorm = qProfile(:) / max(qProfile(:) + eps);
out.qPeaks = out.linesMerged.Q_Ainv(:);
out.qGrid=qGrid_Ainv(:);


end


% =========================================================================
% DEFAULT OPTIONS
% =========================================================================
function opts = set_default_opts_local(opts)

if ~isfield(opts, 'twoThetaGrid_deg') || isempty(opts.twoThetaGrid_deg)
    opts.twoThetaGrid_deg = 0.1:0.02:90;
end

if ~isfield(opts, 'qGrid_Ainv') || isempty(opts.qGrid_Ainv)
    opts.qGrid_Ainv = [];
end

if ~isfield(opts, 'mergeQtol_Ainv') || isempty(opts.mergeQtol_Ainv)
    opts.mergeQtol_Ainv = 1e-4;
end

if ~isfield(opts, 'hklMax') || isempty(opts.hklMax)
    opts.hklMax = [];
end

if ~isfield(opts, 'verbose') || isempty(opts.verbose)
    opts.verbose = true;
end

if ~isfield(opts, 'corrections') || isempty(opts.corrections)
    opts.corrections = struct;
end

if ~isfield(opts.corrections, 'useOccupancy') || isempty(opts.corrections.useOccupancy)
    opts.corrections.useOccupancy = true;
end

if ~isfield(opts.corrections, 'useDebyeWaller') || isempty(opts.corrections.useDebyeWaller)
    opts.corrections.useDebyeWaller = true;
end

if ~isfield(opts.corrections, 'useLorentz') || isempty(opts.corrections.useLorentz)
    opts.corrections.useLorentz = true;
end

if ~isfield(opts.corrections, 'usePolarization') || isempty(opts.corrections.usePolarization)
    opts.corrections.usePolarization = false;
end

if ~isfield(opts.corrections, 'useAnomalous') || isempty(opts.corrections.useAnomalous)
    opts.corrections.useAnomalous = 'auto';
end

if ~isfield(opts.corrections, 'anomalousFcn') || isempty(opts.corrections.anomalousFcn)
    opts.corrections.anomalousFcn = [];
end

if ~isfield(opts.corrections, 'nearEdgeWindow_keV') || isempty(opts.corrections.nearEdgeWindow_keV)
    opts.corrections.nearEdgeWindow_keV = 1.0;
end

if ~isfield(opts, 'profile') || isempty(opts.profile)
    opts.profile = struct;
end

if ~isfield(opts.profile, 'widthModel') || isempty(opts.profile.widthModel)
    opts.profile.widthModel = 'fixed';
end

if ~isfield(opts.profile, 'shape') || isempty(opts.profile.shape)
    opts.profile.shape = 'gaussian';
end

if ~isfield(opts.profile, 'fixedFWHM_deg') || isempty(opts.profile.fixedFWHM_deg)
    opts.profile.fixedFWHM_deg = 0.06;
end

if ~isfield(opts.profile, 'U') || isempty(opts.profile.U)
    opts.profile.U = 0.002;
end

if ~isfield(opts.profile, 'V') || isempty(opts.profile.V)
    opts.profile.V = 0;
end

if ~isfield(opts.profile, 'W') || isempty(opts.profile.W)
    opts.profile.W = 0.003;
end

if ~isfield(opts.profile, 'useSize') || isempty(opts.profile.useSize)
    opts.profile.useSize = false;
end

if ~isfield(opts.profile, 'size_A') || isempty(opts.profile.size_A)
    opts.profile.size_A = Inf;
end

if ~isfield(opts.profile, 'shapeK') || isempty(opts.profile.shapeK)
    opts.profile.shapeK = 0.9;
end

if ~isfield(opts.profile, 'useStrain') || isempty(opts.profile.useStrain)
    opts.profile.useStrain = false;
end

if ~isfield(opts.profile, 'microstrain') || isempty(opts.profile.microstrain)
    opts.profile.microstrain = 0;
end

if ~isfield(opts.profile, 'eta') || isempty(opts.profile.eta)
    opts.profile.eta = 0.3;
end

opts.profile.eta = max(0, min(1, opts.profile.eta));
end


% =========================================================================
% GRID RESOLUTION
% =========================================================================
function [twoThetaGrid_deg, qGrid_Ainv, qMaxWanted] = resolve_grids_local(lambda_A, opts)

twoThetaGrid_deg = opts.twoThetaGrid_deg(:).';
qGrid_Ainv = opts.qGrid_Ainv(:).';

qMaxByEnergy = 4*pi / lambda_A;

if isempty(twoThetaGrid_deg) && isempty(qGrid_Ainv)
    twoThetaGrid_deg = 0.1:0.02:90;
end

% If no Q grid is given, derive one that spans the requested 2theta range.
if isempty(qGrid_Ainv)
    qFromTTH = 4*pi*sind(twoThetaGrid_deg/2) / lambda_A;
    qGrid_Ainv = linspace(min(qFromTTH), min(max(qFromTTH), qMaxByEnergy), numel(twoThetaGrid_deg));
end

% If no 2theta grid is given, derive one from the requested Q grid.
if isempty(twoThetaGrid_deg)
    arg = qGrid_Ainv * lambda_A / (4*pi);
    arg(arg > 1) = NaN;
    twoThetaGrid_deg = 2*asind(arg);
    twoThetaGrid_deg = twoThetaGrid_deg(isfinite(twoThetaGrid_deg));
end

qMaxFromTTH = 4*pi*sind(max(twoThetaGrid_deg)/2) / lambda_A;
qMaxWanted = min(max([qGrid_Ainv(:); qMaxFromTTH]), qMaxByEnergy);

qGrid_Ainv = qGrid_Ainv(qGrid_Ainv <= qMaxByEnergy + 1e-12);
end


% =========================================================================
% HKL SEARCH BOX
% =========================================================================
function [hMax, kMax, lMax] = choose_hkl_box_local(Gstar, dMin, opts)

if ~isempty(opts.hklMax)
    if numel(opts.hklMax) == 1
        hMax = opts.hklMax;
        kMax = opts.hklMax;
        lMax = opts.hklMax;
    else
        hMax = opts.hklMax(1);
        kMax = opts.hklMax(2);
        lMax = opts.hklMax(3);
    end
    return
end

% Reciprocal basis lengths from diagonal elements of Gstar.
astar = sqrt(Gstar(1,1));
bstar = sqrt(Gstar(2,2));
cstar = sqrt(Gstar(3,3));

% Conservative rectangular HKL search box.
% The exact admissible reflections are selected afterward using:
%
%   [h k l] * Gstar * [h k l]' <= 1/dMin^2
%
% The rectangular box is intentionally loose but safe.
hMax = max(1, ceil(1/(dMin*astar)) + 1);
kMax = max(1, ceil(1/(dMin*bstar)) + 1);
lMax = max(1, ceil(1/(dMin*cstar)) + 1);
end


% =========================================================================
% LINE-WIDTH MODEL
% =========================================================================
function fwhm_deg = local_fwhm_tth_deg_local(twoTheta_deg, lambda_A, profile)

theta_rad = (twoTheta_deg/2) * pi/180;

switch lower(profile.widthModel)
    case 'fixed'
        % Every peak has the same width in 2theta.
        fwhm_deg = profile.fixedFWHM_deg;

    case 'caglioti'
        % Standard empirical instrumental-width model:
        %   FWHM^2 = U*tan(theta)^2 + V*tan(theta) + W
        tanth = tan(theta_rad);
        H2 = profile.U * tanth.^2 + profile.V * tanth + profile.W;
        H2 = max(H2, eps);
        fwhm_deg = sqrt(H2);

    otherwise
        error('cif2powder_CM:BadWidthModel', ...
            'Unknown profile.widthModel: %s', profile.widthModel);
end

% Optional Scherrer-type size broadening.
if profile.useSize && isfinite(profile.size_A) && profile.size_A > 0
    betaSize_rad = profile.shapeK * lambda_A ./ max(profile.size_A * cos(theta_rad), eps);
    betaSize_deg = betaSize_rad * 180/pi;
    fwhm_deg = sqrt(fwhm_deg.^2 + betaSize_deg.^2);
end

% Optional microstrain broadening.
if profile.useStrain && profile.microstrain > 0
    betaStrain_rad = 4 * profile.microstrain * tan(theta_rad);
    betaStrain_deg = betaStrain_rad * 180/pi;
    fwhm_deg = sqrt(fwhm_deg.^2 + betaStrain_deg.^2);
end

fwhm_deg = max(fwhm_deg, 1e-6);
end

function fwhmQ = tth_fwhm_to_q_fwhm_local(twoTheta_deg, fwhmTTH_deg, lambda_A)
% Convert a local width in 2theta to a local width in Q using the
% derivative dQ/d(2theta).
theta_deg = twoTheta_deg / 2;
dQd2theta_deg = (2*pi/lambda_A) * cosd(theta_deg) * (pi/180);
fwhmQ = abs(dQd2theta_deg) * fwhmTTH_deg;
fwhmQ = max(fwhmQ, 1e-8);
end


% =========================================================================
% PROFILE BUILDER
% =========================================================================
function prof = build_profile_variable_width_local(xGrid, x0, amp, fwhm, profile)

prof = zeros(size(xGrid));

for ii = 1:numel(x0)
    switch lower(profile.shape)
        case 'gaussian'
            prof = prof + amp(ii) * gaussian_unit_area_local(xGrid, x0(ii), fwhm(ii));

        case 'pvoigt'
            eta = profile.eta;
            prof = prof + amp(ii) * ...
                ((1-eta) * gaussian_unit_area_local(xGrid, x0(ii), fwhm(ii)) + ...
                eta    * lorentz_unit_area_local(xGrid, x0(ii), fwhm(ii)));

        otherwise
            error('cif2powder_CM:BadProfileShape', ...
                'Unknown profile.shape: %s', profile.shape);
    end
end
end

function y = gaussian_unit_area_local(x, x0, fwhm)
sigma = fwhm / (2*sqrt(2*log(2)));
y = exp(-0.5*((x-x0)/sigma).^2) / (sigma * sqrt(2*pi));
end

function y = lorentz_unit_area_local(x, x0, fwhm)
gamma = fwhm / 2;
y = (gamma/pi) ./ ((x-x0).^2 + gamma.^2);
end


% =========================================================================
% CM COEFFICIENT ACCESS
% =========================================================================
function [rec, neutralName, Z] = get_cm_record_local(typeName)

if isstring(typeName)
    typeName = char(typeName);
end
typeName = strtrim(typeName);

exactName = cleanup_species_name_local(typeName);

% Extract a neutral element symbol from a CIF atom type, for example in
% the LaB6 case, B0 -> B, La0 -> La, La3+ -> La
tok = regexp(exactName, '^[A-Z][a-z]?', 'match', 'once');
if isempty(tok)
    error('cif2powder_CM:BadSpecies', ...
        'Could not infer element symbol from "%s".', typeName);
end
neutralName = tok;

% Try the exact name first.
try
    [rec, Z] = CMcoef_cif(exactName);
    validate_cm_output_local(rec, Z, exactName);
    rec = rec(:);
    return
catch
end

% Fall back to the neutral element symbol.
try
    [rec, Z] = CMcoef_cif(neutralName);
    validate_cm_output_local(rec, Z, neutralName);
    rec = rec(:);
    return
catch ME
    error('cif2powder_CM:NoCMMatch', ...
        'Could not find CM coefficients for CIF type "%s" (cleaned "%s", neutral "%s"). Original error: %s', ...
        typeName, exactName, neutralName, ME.message);
end
end

function validate_cm_output_local(rec, Z, nameUsed)
if isempty(rec) || numel(rec) ~= 11
    error('cif2powder_CM:BadCMcoef', ...
        'CMcoef_cif returned an invalid coefficient vector for "%s".', nameUsed);
end
if isempty(Z) || ~isscalar(Z) || ~isfinite(Z)
    error('cif2powder_CM:BadZ', ...
        'CMcoef_cif returned an invalid Z for "%s".', nameUsed);
end
end

function f0 = eval_cm_f0_local(rec, s)
% CM record layout:
%   [a1 a2 a3 a4 a5 c b1 b2 b3 b4 b5]'
a = rec(1:5);
c = rec(6);
b = rec(7:11);

f0 = c + sum(a .* exp(-b * s.^2));
end

function tf = is_anomalous_enabled_local(flag)
if islogical(flag)
    tf = flag;
elseif ischar(flag)
    tf = strcmpi(flag, 'auto') || strcmpi(flag, 'true') || strcmpi(flag, 'yes');
else
    tf = false;
end
end


% =========================================================================
% APPROXIMATE EDGE CHECKER
% =========================================================================
function tf = is_near_edge_local(elemNeutral, EkeV, window_keV)

tf = false;
edges = approximate_edge_energies_local(elemNeutral);

if isempty(edges)
    return
end

if any(abs(edges(:) - EkeV) <= window_keV)
    tf = true;
end
end

function edges_keV = approximate_edge_energies_local(elemNeutral)
% Minimal local list, only for warning logic in "auto" mode.
% These values are NOT a substitute for a true fp/fpp table.
switch elemNeutral
    case 'B'
        edges_keV = 0.188;
    case 'La'
        edges_keV = [5.48 5.89 6.27 38.9];
    otherwise
        edges_keV = [];
end
end


% =========================================================================
% CIF PARSING
% =========================================================================
function cif = read_cif_basic_local(cifFile)

txt = fileread(cifFile);
txt = strrep(txt, sprintf('\r\n'), sprintf('\n'));
txt = strrep(txt, sprintf('\r'), sprintf('\n'));

lines = regexp(txt, '\n', 'split');
lines = lines(:);

% Remove trailing comments beginning with #.
for i = 1:numel(lines)
    k = strfind(lines{i}, '#');
    if ~isempty(k)
        lines{i} = lines{i}(1:k(1)-1);
    end
end

cif = struct;
cif.a = get_tag_number_local(lines, {'_cell_length_a'});
cif.b = get_tag_number_local(lines, {'_cell_length_b'});
cif.c = get_tag_number_local(lines, {'_cell_length_c'});
cif.alpha = get_tag_number_local(lines, {'_cell_angle_alpha'});
cif.beta = get_tag_number_local(lines, {'_cell_angle_beta'});
cif.gamma = get_tag_number_local(lines, {'_cell_angle_gamma'});

cif.symops = {};
cif.atom = struct('label', {{}}, 'type', {{}}, 'x', [], 'y', [], 'z', [], 'occ', [], 'Biso', []);

i = 1;
while i <= numel(lines)
    s = strtrim(lines{i});

    if strcmpi(s, 'loop_')
        j = i + 1;
        tags = {};

        % Read the loop column names.
        while j <= numel(lines)
            sj = strtrim(lines{j});
            if ~isempty(sj) && sj(1) == '_'
                tok = tokenize_cif_line_local(sj);
                tags{end+1} = tok{1}; 
                j = j + 1;
            else
                break
            end
        end

        % Read the loop rows until the next loop or tag block.
        rows = {};
        while j <= numel(lines)
            sj = strtrim(lines{j});
            if isempty(sj)
                j = j + 1;
                continue
            end

            if strcmpi(sj, 'loop_') || ...
                    (~isempty(sj) && sj(1) == '_') || ...
                    strncmpi(sj, 'data_', 5)
                break
            end

            rows{end+1} = tokenize_cif_line_local(lines{j}); 
            j = j + 1;
        end

        % Look for symmetry operation loops.
        iSym = find(strcmpi(tags, '_space_group_symop_operation_xyz') | ...
            strcmpi(tags, '_space_group_symop.operation_xyz') | ...
            strcmpi(tags, '_symmetry_equiv_pos_as_xyz'), 1);

        if ~isempty(iSym)
            symops = {};
            for r = 1:numel(rows)
                row = rows{r};
                if numel(row) >= iSym
                    symops{end+1} = strip_quotes_local(row{iSym}); 
                end
            end
            cif.symops = symops;
        end

        % Look for atomic position loops.
        hasX = any(strcmpi(tags, '_atom_site_fract_x'));
        hasY = any(strcmpi(tags, '_atom_site_fract_y'));
        hasZ = any(strcmpi(tags, '_atom_site_fract_z'));

        if hasX && hasY && hasZ
            ix = find(strcmpi(tags, '_atom_site_fract_x'), 1);
            iy = find(strcmpi(tags, '_atom_site_fract_y'), 1);
            iz = find(strcmpi(tags, '_atom_site_fract_z'), 1);

            ilab = find(strcmpi(tags, '_atom_site_label'), 1);
            ityp = find(strcmpi(tags, '_atom_site_type_symbol'), 1);
            iocc = find(strcmpi(tags, '_atom_site_occupancy'), 1);

            iB = find(strcmpi(tags, '_atom_site_B_iso_or_equiv'), 1);
            iU = find(strcmpi(tags, '_atom_site_U_iso_or_equiv'), 1);

            label = {};
            type = {};
            x = [];
            y = [];
            z = [];
            occ = [];
            Biso = [];

            for r = 1:numel(rows)
                row = rows{r};

                if numel(row) < max([ix iy iz])
                    continue
                end

                xr = parse_cif_number_local(row{ix});
                yr = parse_cif_number_local(row{iy});
                zr = parse_cif_number_local(row{iz});

                if any(isnan([xr yr zr]))
                    continue
                end

                if ~isempty(ilab) && numel(row) >= ilab
                    lab = strip_quotes_local(row{ilab});
                else
                    lab = sprintf('A%d', r);
                end

                if ~isempty(ityp) && numel(row) >= ityp
                    typ = strip_quotes_local(row{ityp});
                else
                    typ = infer_symbol_from_label_local(lab);
                end

                if ~isempty(iocc) && numel(row) >= iocc
                    occr = parse_cif_number_local(row{iocc});
                    if isnan(occr)
                        occr = 1;
                    end
                else
                    occr = 1;
                end

                if ~isempty(iB) && numel(row) >= iB
                    Br = parse_cif_number_local(row{iB});
                    if isnan(Br)
                        Br = 0;
                    end
                elseif ~isempty(iU) && numel(row) >= iU
                    Ur = parse_cif_number_local(row{iU});
                    if isnan(Ur)
                        Ur = 0;
                    end
                    Br = 8*pi^2*Ur;
                else
                    Br = 0;
                end

                label{end+1,1} = lab; 
                type{end+1,1} = typ; 
                x(end+1,1) = xr; 
                y(end+1,1) = yr; 
                z(end+1,1) = zr; 
                occ(end+1,1) = occr; 
                Biso(end+1,1) = Br; 
            end

            cif.atom.label = label;
            cif.atom.type = type;
            cif.atom.x = x;
            cif.atom.y = y;
            cif.atom.z = z;
            cif.atom.occ = occ;
            cif.atom.Biso = Biso;
        end

        i = j;
    else
        i = i + 1;
    end
end

if isempty(cif.symops)
    cif.symops = {'x,y,z'};
end

if isempty(cif.atom.x)
    error('cif2powder_CM:NoAtoms', ...
        'No atomic fractional coordinates were found in the CIF.');
end
end

function toks = tokenize_cif_line_local(s)
toks = regexp(s, '''[^'']*''|"[^"]*"|\S+', 'match');
end

function s = strip_quotes_local(s)
s = strtrim(s);
if isempty(s)
    return
end

if (s(1) == '''' && s(end) == '''') || (s(1) == '"' && s(end) == '"')
    s = s(2:end-1);
end
end

function x = parse_cif_number_local(s)
s = strip_quotes_local(strtrim(s));

if isempty(s) || strcmp(s,'.') || strcmp(s,'?')
    x = NaN;
    return
end

% Remove crystallographic uncertainty notation, for example 4.1(2)->4.1
s = regexprep(s, '\([^\)]*\)', '');
x = str2double(s);
end

function val = get_tag_number_local(lines, tagList)
val = NaN;

for it = 1:numel(tagList)
    tag = tagList{it};

    for i = 1:numel(lines)
        s = strtrim(lines{i});

        if numel(s) >= numel(tag) && strcmpi(s(1:numel(tag)), tag)
            tok = tokenize_cif_line_local(s);

            if numel(tok) >= 2
                val = parse_cif_number_local(tok{2});
            elseif i < numel(lines)
                val = parse_cif_number_local(strtrim(lines{i+1}));
            end

            if ~isnan(val)
                return
            end
        end
    end
end

if isnan(val)
    error('cif2powder_CM:MissingTag', ...
        'Missing CIF tag: %s', tagList{1});
end
end


% =========================================================================
% ASYMMETRIC-UNIT EXPANSION
% =========================================================================
function atomsFull = expand_asymmetric_unit_local(cif)

tol = 1e-6;

xAll = [];
yAll = [];
zAll = [];
occAll = [];
BisoAll = [];
typeAll = {};
labelAll = {};

for ia = 1:numel(cif.atom.x)
    p0 = [cif.atom.x(ia), cif.atom.y(ia), cif.atom.z(ia)];
    xyz = zeros(numel(cif.symops), 3);

    for is = 1:numel(cif.symops)
        xyz(is,:) = apply_symop_local(cif.symops{is}, p0);
    end

    % Wrap all generated positions back into the unit cell.
    xyz = mod(xyz, 1);

    % Remove duplicates generated by symmetry or special positions.
    xyzKey = round(xyz / tol) * tol;
    [~, iu] = unique(xyzKey, 'rows', 'stable');
    xyz = xyz(iu,:);

    nEq = size(xyz,1);

    xAll = [xAll; xyz(:,1)];
    yAll = [yAll; xyz(:,2)];
    zAll = [zAll; xyz(:,3)];
    occAll = [occAll; cif.atom.occ(ia) * ones(nEq,1)];
    BisoAll = [BisoAll; cif.atom.Biso(ia) * ones(nEq,1)];
    typeAll = [typeAll; repmat(cif.atom.type(ia), nEq, 1)];
    labelAll = [labelAll; repmat(cif.atom.label(ia), nEq, 1)];
end

atomsFull = struct;
atomsFull.x = xAll;
atomsFull.y = yAll;
atomsFull.z = zAll;
atomsFull.occ = occAll;
atomsFull.Biso = BisoAll;
atomsFull.type = typeAll;
atomsFull.label = labelAll;
end

function xyzOut = apply_symop_local(symStr, xyzIn)

s = lower(strtrim(symStr));
s = strrep(s, '''', '');
s = strrep(s, '"', '');
s = strrep(s, ' ', '');

parts = strsplit(s, ',');
if numel(parts) ~= 3
    error('cif2powder_CM:BadSymOp', ...
        'Could not parse symmetry operation: %s', symStr);
end

x = xyzIn(1);
y = xyzIn(2);
z = xyzIn(3);

xyzOut = zeros(1,3);
xyzOut(1) = eval_sym_expr_local(parts{1}, x, y, z);
xyzOut(2) = eval_sym_expr_local(parts{2}, x, y, z);
xyzOut(3) = eval_sym_expr_local(parts{3}, x, y, z);
end

function val = eval_sym_expr_local(expr, x, y, z)

expr = strrep(expr, '-', '+-');
if ~isempty(expr) && expr(1) == '+'
    expr = expr(2:end);
end

toks = strsplit(expr, '+');
val = 0;

for it = 1:numel(toks)
    tok = toks{it};

    if isempty(tok)
        continue
    end

    if ~isempty(strfind(tok, 'x'))
        c = strrep(tok, 'x', '');
        coeff = parse_linear_coeff_local(c);
        val = val + coeff * x;

    elseif ~isempty(strfind(tok, 'y'))
        c = strrep(tok, 'y', '');
        coeff = parse_linear_coeff_local(c);
        val = val + coeff * y;

    elseif ~isempty(strfind(tok, 'z'))
        c = strrep(tok, 'z', '');
        coeff = parse_linear_coeff_local(c);
        val = val + coeff * z;

    else
        val = val + parse_fraction_local(tok);
    end
end
end

function coeff = parse_linear_coeff_local(s)
if isempty(s)
    coeff = 1;
elseif strcmp(s, '-')
    coeff = -1;
else
    coeff = str2double(s);
    if isnan(coeff)
        if ~isempty(strfind(s, '-'))
            coeff = -1;
        else
            coeff = 1;
        end
    end
end
end

function num = parse_fraction_local(s)
s = strtrim(s);

if isempty(s)
    num = 0;
    return
end

if ~isempty(strfind(s, '/'))
    p = strsplit(s, '/');
    num = str2double(p{1}) / str2double(p{2});
else
    num = str2double(s);
end

if isnan(num)
    error('cif2powder_CM:BadNumericToken', ...
        'Could not parse numeric token: %s', s);
end
end


% =========================================================================
% METRIC TENSOR
% =========================================================================
function G = cell_metric_local(a,b,c,alpha,beta,gamma)

ca = cosd(alpha);
cb = cosd(beta);
cg = cosd(gamma);

G = [a^2,    a*b*cg, a*c*cb; ...
    a*b*cg, b^2,    b*c*ca; ...
    a*c*cb, b*c*ca, c^2];
end


% =========================================================================
% SYMBOL CLEANUP
% =========================================================================
function s = cleanup_species_name_local(s)
if isstring(s)
    s = char(s);
end
s = strtrim(s);
s = regexprep(s, '\s+', '');
s = strrep(s, '"', '');
s = strrep(s, '''', '');
end

function sym = infer_symbol_from_label_local(lab)
tok = regexp(lab, '[A-Z][a-z]?', 'match', 'once');
if isempty(tok)
    error('cif2powder_CM:BadLabelSymbol', ...
        'Could not infer chemical symbol from label "%s".', lab);
end
sym = tok;
end


