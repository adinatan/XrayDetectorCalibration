%% SELECT A RUN. Edit the matching block below, then run this whole script.
example = 'cxi';       % 'xcs' ePix | 'aps' PILATUS | 'cxi' JUNGFRAU | 'all' | 'custom'
showPlots = true;
saveResult = false;    % true writes <input>_pose.mat
device = 'cpu';        % 'cpu', 'gpu', 'auto' (powder search only)
uncertainty = true;
makeQPhi = true;
folder = fileparts(mfilename('fullpath'));

% Pose [beamX_mm beamY_mm distance_mm tiltX_deg tiltY_deg]
% Energy in keV. [] uses photon_energy in eV. q in inverse Angstrom.
% Rectangles [module rowFirst rowLast colFirst colLast], 1-based inclusive.
runs = {lower(char(example))};
if strcmpi(example,'all'), runs = {'xcs','aps','cxi'}; end
results = struct();
for runIndex = 1:numel(runs)
    cfg = struct();                         % start clean on every run
    switch runs{runIndex}
    case 'xcs'                              % ePix10ka 2M, LaB6 run 9
        detector = 'epix2m';
        reference = 'lab6';
        file = fullfile(folder,'epix_run9.mat');
        energy_keV = 18.0;                  % original override, MAT median 18.225
        initialPose = [0 0 80 0 0];
        halfWidth = [3 3 5 5 5];
        fitRange = [0.3 9.5];
        length_mm = 0; minRadius_mm = 0; blockSize = 1;
        edgePixels = 5; seamPixels = 1; cdte = false;
        rectangles = [5 25 50 177 352; 5 80 110 177 352; ...
                      5 160 190 177 352; 11 300 384 1 150];
        minSectors = 8; polFractionY = 0; dq = .005;
        backgroundOrder = -1; pitch_um = 100; referenceFile = '';
    case 'aps'                              % PILATUS3 2M CdTe, LaB6
        detector = 'pilatus2m';
        reference = 'lab6';
        file = fullfile(folder,'lab6avg_tz400.mat');
        energy_keV = 59.0;                  % previous APS script, verify for new runs
        pitch_um = 172;
        initialPose = [50*.172 1605*.172 780 0 0]; % center in mm, first-ring estimate
        halfWidth = [25*.172 30*.172 55 2 2];
        fitRange = [0.3 14];
        length_mm = 0; minRadius_mm = 0; blockSize = 1;
        edgePixels = 0; seamPixels = 0; cdte = true;
        rectangles = [1 385 385 737 737; 1 1128 1128 1162 1162]; % two hot pixels
        minSectors = 3; polFractionY = 0; dq = .003;
        backgroundOrder = -1; referenceFile = '';
    case 'cxi'                              % JUNGFRAU 4M, SF6 exercise
        detector = 'jungfrau4m';
        reference = 'sf6';
        file = fullfile(folder,'sf6_run610.mat');
        energy_keV = [];
        initialPose = [0 0 80 0 0];
        halfWidth = [4 4 18 5 5];
        fitRange = [.8 Inf];
        length_mm = 2.4; minRadius_mm = 9; blockSize = 16;
        edgePixels = 3; seamPixels = 2; cdte = false;
        rectangles = zeros(0,5);
        minSectors = 8; polFractionY = 0; dq = .01;
        backgroundOrder = 2; pitch_um = 75; referenceFile = '';
    case 'custom'                           % edit for your own data
        detector = 'mapped';  % 'jungfrau500k','jungfrau1m','jungfrau2m','jungfrau4m','jungfrau8m'
        % 'epix10k','epixquad','epix2m','epix100a','epixhr2x2','epixm320','epixuhr'
        % 'cspad','cspad2x2','pnccd','pilatus2m','pilatus4_2m','eiger4m','eiger2_4m'
        % 'flat','rayonix','mapped' or see detector_layout()
        reference = 'lab6';   % 'lab6_660c','ceo2','si','agbeh','cif','peaks','tabulated'
        % 'sf6','xe','kr','ar','ne','he','n2','o2','i2','co2','molecule'
        file = fullfile(folder,'my_image.mat');
        energy_keV = [];
        initialPose = [0 0 100 0 0];
        halfWidth = [5 5 20 5 5];
        fitRange = [0 Inf];
        length_mm = 0; minRadius_mm = 0; blockSize = 1;
        edgePixels = 0; seamPixels = 0; cdte = false;
        rectangles = zeros(0,5);
        minSectors = 8; polFractionY = 0; dq = .01;
        backgroundOrder = -1; % intensity only, -1 scale only, 0 constant, 1 linear, 2 quadratic
        pitch_um = [];        % [] uses layout or survey. Specify for flat and Rayonix
        referenceFile = '';   % e.g. fullfile(folder,'sf6_table.csv')
    otherwise
        error('Choose xcs, aps, cxi, custom or all.');
    end

    %% Input fields, source geometry and outputs
    d = detector_layout(detector);
    cfg.detector = d.name;
    cfg.reference = lower(char(reference));
    cfg.fields = struct('image',d.fields{1},'x',d.fields{2},'y',d.fields{3}, ...
        'z',d.fields{4},'mask',d.fields{5},'energy','photon_energy','empty','');
    if strcmp(runs{runIndex},'custom')
        % cfg.fields.image = 'image'; cfg.fields.mask = 'mask';
        % cfg.fields.x = 'x'; cfg.fields.y = 'y'; cfg.fields.z = 'z'; % um
        % cfg.fields.empty = 'blank';
    end
    cfg.emptyScale = 1;
    if isempty(pitch_um), pitch_um = d.pitch; end
    cfg.pitch_um = pitch_um;
    cfg.cdte = cdte;
    cfg.beam = struct('EkeV',energy_keV,'energyOffset_eV',0,'energyTrimPct',50);
    cfg.geometry = struct('depthSign',-1,'zReference_um',[],'polFractionY',polFractionY);
    cfg.initialP = initialPose;
    cfg.halfWidth = halfWidth;
    cfg.mask = struct('edgePixels',edgePixels,'seamPixels',seamPixels, ...
        'minRadius_mm',minRadius_mm,'rectangles',rectangles);
    cfg.cellLength_mm = length_mm;
    cfg.qRange = fitRange;
    cfg.diagnostics.computeUncertainty = uncertainty;
    [~,stem] = fileparts(file);
    cfg.output = struct('makePlots',showPlots,'runQPhi',makeQPhi,'saveMat',saveResult, ...
        'matFile',fullfile(folder,[stem '_pose.mat']),'dq',dq,'nPhi',360);

    %% Reference and continuous-intensity options
    cfg.backgroundOrder = backgroundOrder;
    cfg.blockSize = blockSize;
    cfg.nFit = 40000;
    cfg.nCoarse = 3500;
    cfg.ref = struct('rSF_A',1.561,'rms_A',[.044 .061 .056],'file',referenceFile, ...
        'q',[],'I',[],'sigma',[],'fp',0,'fpp',0,'lattice_A',[],'orders',1:10, ...
        'atoms',{{}},'xyz_A',[],'pairRMS_A',[]);
    % cfg.ref.atoms = {'O','C','O'}; cfg.ref.xyz_A = [-1.162 0 0;0 0 0;1.162 0 0];
    % cfg.ref.q = q; cfg.ref.I = I; cfg.ref.sigma = sigma;

    %% Powder search, refinement and validation
    cfg.powder.prep=struct('backgroundSigmaPx',3,'backgroundRadiusPx',14,'bankRows',48, ...
        'bankCols',176,'thresholdPercentile',98,'thresholdSigma',2.5, ...
        'maxScorePixels',6000, ...
        'weightOffset',0.25,'minObjectPixels',2);
    cfg.powder.ref=struct('cifFile',fullfile(folder,'1000057.cif'),'powderFcn','cif2powder_CM', ...
        'qGrid_Ainv',[],'minRelPeakI',0.004, ...
        'profileFwhmQ_Ainv',0.035,'qPeaks_Ainv',[],'peakI',[],'powderOptions',struct);
    cfg.powder.prior=struct('mainTiltAxis','both','tiltDeg',0,'tiltSign',0, ...
        'constrainBounds',false,'tiltSigma_deg',12,'tiltPenaltyWeight',0, ...
        'penaltyType','none','maxPenalty',0);
    cfg.powder.compute=struct('device',device,'autoBenchmark',true,'autoBenchmarkCandidates',2048, ...
        'autoGpuMinSpeedup',1.05,'cpuBlockCandidates',128,'gpuBlockCandidates',1024, ...
        'gpuPrecision','single','cpuParallel','auto','hitLookupDQ_Ainv',1e-5, ...
        'gpuRequired',false,'resetGPU',false);
    cfg.powder.lut=struct('nGlobal',24000,'nLocalSeeds',[8 5 3],'nLocalPerSeed',[3000 2200 1400], ...
        'topK',40,'localHalfWidth',[0.8 0.8 1.5 2 2;0.25 0.25 0.5 0.7 0.7;0.08 0.08 0.15 0.25 0.25], ...
        'peakSigmaQ_Ainv',0.035,'progressEvery',20000,'coarsePointCount',600, ...
        'globalFullRescoreTopK',350,'localFullRescoreTopK',[300 200 120], ...
        'seedMinDistance',[0.8 0.65 0.5],'useGridIfSmall',true, ...
        'gridStep',[0.75 0.75 0.75 2.5 2.5],'maxGridCandidates',60000, ...
        'priorGridXCount',5,'priorGridYCount',5,'priorGridZStep_mm',1, ...
        'priorMainTiltOffsets_deg',-4:2:4,'priorMinorTiltOffsets_deg',[-2 0 2], ...
        'includeBroadAnchorGrid',true,'broadAnchorXCount',5,'broadAnchorYCount',5, ...
        'broadAnchorZCount',5,'broadAnchorTiltStep_deg',2.5,'sobolSkipOffset',0);
    cfg.powder.assign=struct('maxDQ_Ainv',0.075,'minAssignedPixels',100,'maxRefinePixels',6000);
    cfg.powder.opt=struct('topKToRefine',5,'refineMinDistance',0.18,'reassignCycles',35, ...
        'reassignParamTol',2e-4,'robustScaleQ_Ainv',0.01,'maxIter',500, ...
        'maxFunEvals',2000,'solver','fminsearch','stepTolerance',1e-7, ...
        'functionTolerance',1e-9,'optimalityTolerance',1e-7);
    cfg.powder.search=struct('autoExpandBounds',false,'maxRounds',3, ...
        'enforceMinimumGlobalCandidates',false,'minimumGlobalCandidates',60000, ...
        'edgeFraction',0.035,'hardEdgeFraction',0.01,'minAcceptablePeakScore',0.72, ...
        'maxAcceptableWRMS_Ainv',0.025,'resampleOnLowScore',false,'samplingGrowth',1.8, ...
        'expandFraction',[0.6 0.6 0.6 0.5 0.5],'expandParameters',true(1,5), ...
        'absoluteLimits',[initialPose(:)-halfWidth(:) initialPose(:)+halfWidth(:)]);
    cfg.powder.validation=struct('minLines',4,'minTiles',6,'minAzimuthSectors',minSectors, ...
        'nAzimuthSectors',12,'minAssignedFraction',0.65);
    cfg.powder.validation.checkFirstSix = ismember(runs{runIndex},{'xcs','aps'}) && strcmp(cfg.reference,'lab6');
    if strcmp(cfg.reference,'agbeh')
        cfg.powder.lut.peakSigmaQ_Ainv = .003;
        cfg.powder.assign.maxDQ_Ainv = .012;
        cfg.powder.opt.robustScaleQ_Ainv = .002;
        cfg.powder.search.maxAcceptableWRMS_Ainv = .005;
    end

    %% Run and expose the maps for the selected dataset
    clear out Q PHI MASK CORR
    out = detector_calibration(file,cfg);
    p = out.params;
    Q = out.geom.qMap;
    PHI = out.geom.phiMap;
    MASK = out.mask;
    CORR = out.geom.totalCorr;
    results.(runs{runIndex}) = struct('params',p,'validation',out.validation, ...
        'energy_keV',out.input.energy_keV,'uncertainty',out.uncertainty);
end
