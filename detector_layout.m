function d=detector_layout(name)
% Modular entries list [fast slow modules]. Frames list [rows columns].
% Layout constants for DECTRIS follow pyFAI _dectris.py, 2026.9.
if nargin==0, name='list'; end
names={'jungfrau500k','jungfrau1m','jungfrau2m','jungfrau4m','jungfrau8m', ...
 'epix10k','epixquad','epix2m','epix100a','cspad2x2','cspad', ...
 'pilatus100k','pilatus200k','pilatus300k','pilatus300kw','pilatus900k','pilatus1m','pilatus2m','pilatus6m', ...
 'pilatus4_260k','pilatus4_260kw','pilatus4_1m','pilatus4_2m','pilatus4_4m', ...
 'eiger500k','eiger1m','eiger4m','eiger9m','eiger16m', ...
 'eiger2_250k','eiger2_500k','eiger2_1m','eiger2_1mw','eiger2_2mw','eiger2_4m','eiger2_9m','eiger2_16m', ...
 'rayonix','flat','mapped','epixhr2x2','epixm320','epixuhr','pnccd'};
key=lower(char(name));
switch key
    case 'list', d=names; return
    case {'epix10ka2m','epix10k2m'}, key='epix2m';
    case 'epix10kaquad', key='epixquad';
    case 'epix10ka', key='epix10k';
    case 'pilatus3_2m', key='pilatus2m';
    case 'jungfrau0.5m', key='jungfrau500k';
    case 'jugnfrau4m', key='jungfrau4m';
end
i=find(strcmp(key,names),1);
assert(~isempty(i),'Unknown detector. Run detector_layout() for names.');
d=struct('name',key,'mapped',i<=11 || strcmp(key,'mapped'),'shape',[], ...
    'pitch',[],'chip',[],'module',[],'gap',[],'fields',{{'image','x','y','z','mask'}});
if i>=41
    % ePixHR assembled 2x2 panel, ePixM/UHR ASIC stacks, pnCCD quadrants
    formats=[384 288 1 100;384 192 4 50;192 168 4 100;512 512 4 75];
    d.mapped=true;
    d.shape=formats(i-40,1:3);
    d.pitch=formats(i-40,4);
    if i==41, d.chip=[192 144]; end
elseif i<=5
    n=[1 2 4 8 16]; d.shape=[1024 512 n(i)]; d.pitch=75; d.chip=[256 256];
    d.fields={'imJF','xJF','yJF','zJF','mask0'};
elseif i<=8
    n=[1 4 16]; d.shape=[384 352 n(i-5)]; d.pitch=100; d.chip=[192 176];
    d.fields={'im10k2M','x2M','y2M','z2M','mask0'};
elseif i==9
    d.shape=[768 704 1]; d.pitch=50; d.chip=[384 352];
elseif i<=11
    d.shape=[388 185 2+30*(i==11)]; d.pitch=109.92; d.chip=[194 185];
elseif i<=37
    sizes=[195 487;407 487;619 487;195 1475;619 1475;1043 981;1679 1475;2527 2463; ...
        530 513;255 1033;1080 1033;1630 1553;2180 2073; ...
        514 1030;1065 1030;2167 2070;3269 3110;4371 4150; ...
        512 512;512 1028;1062 1028;512 2068;512 4148;2162 2068;3262 3108;4362 4148];
    d.shape=[sizes(i-11,:) 1];
    if i<=19
        d.pitch=172; d.module=[195 487]; d.gap=[17 7];
    elseif i<=24
        d.pitch=150; d.module=[255 513]; d.gap=[20 7];
    elseif i<=29
        d.pitch=75; d.module=[514 1030]; d.gap=[37 10];
    else
        d.pitch=75; d.module=[512 1028]; d.gap=[38 12];
    end
    if i==18, d.fields{1}='lab6_avg'; end
end
end
