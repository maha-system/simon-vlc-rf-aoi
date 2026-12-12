%% AoI in FD cooperative mixed VLC/RF NOMA
clear; clc; close all;
%% ---------------- Parameters ----------------
d1 = 3;  d2 = 5;  d3 = 2;                     % distances (m): AP-UE1, AP-UE2, UE1-UE2
phi = 3;                                      % RF path-loss exponent
P_dBm = 0:2:30;                               % AP electrical (VLC) / radiated (RF-only) power
Prel = 1e-3*10^(10/10);                       % relay transmit power (W)
sv2 = 1e-3*10^(-84/10);                       % VLC noise variance (W)
sr2 = 1e-3*10^(-101/10);                      % RF noise variance (W)
Theta = 15*pi/180;                            % LED semi-angle
PsiFOV = 30*pi/180;                           % photodetector field of view
Apd = 1e-4;                                   % photodetector area (m^2)
nc = 1.5;                                     % refractive index
Ts = 0.9;                                     % optical filter gain
scenarios = struct('name',{'Weak','Moderate','Strong'}, ...
                   'alpha',{8.1,4.2,2.2}, 'beta',{4,3,2});
N = 80;                                       % information bits
m = 100;                                      % channel uses
M = 30;                                       % Gauss-Chebyshev terms
mHD = m;                                      % channel uses per HD phase
w = [0.5 0.5];                                % EWSAoI weights of UE1, UE2
Nmc = 1e6;                                    % Monte Carlo slots
rsi_dB = -30;                                 % RF-only mean RSI power relative to Prel (dB), assumed
xAxis = 'P';                                  % 'rx' | 'tx' | 'P'
params = struct('d1',d1,'d2',d2,'d3',d3,'phi',phi,'P_dBm',P_dBm,'Prel',Prel, ...
                'sv2',sv2,'sr2',sr2,'Theta',Theta,'PsiFOV',PsiFOV,'Apd',Apd, ...
                'nc',nc,'Ts',Ts,'scenarios',scenarios,'N',N,'m',m,'M',M, ...
                'mHD',mHD,'w',w,'Nmc',Nmc,'rsi_dB',rsi_dB);
resBase = runAll(params,0.2,0.8);             % baseline power allocation
resAlt  = runAll(params,0.4,0.6);             % power-allocation alternative test
allAoi = [resBase.ana.aoi(:); resBase.sim.aoi(:)];
aoiLim = [1, 1.05*max(allAoi(isfinite(allAoi)))]; 
%% ---------------- x-axis ----------------
lambOrder = -log(2)/log(cos(Theta));          % Lambertian order
concGain = nc^2/sin(PsiFOV)^2;                % optical concentrator gain
hL1 = (lambOrder+1)*Apd/(2*pi*d1^2)*Ts*concGain;
switch xAxis
    case 'P',  xVals = P_dBm;                                      xLabel = 'P (dBm)';
    case 'tx', xVals = P_dBm - 10*log10(1e3*sv2);                  xLabel = 'SNR (dB)';
    case 'rx', xVals = P_dBm - 10*log10(1e3*sv2) + 20*log10(hL1);  xLabel = 'SNR (dB)';
end
%% ---------------- Plot settings ----------------
numScen = numel(scenarios);
schemeNames = resBase.schemeNames;
numSchemes = numel(schemeNames);
regimeNames = {scenarios.name};
lineStyles = {'-','--',':'};
colors = [0 0.447 0.741; 0.85 0.325 0.098; 0.929 0.694 0.125; 0.494 0.184 0.556; 0.466 0.674 0.188];
markers = {'o','s','^','d','x'};
blerLim = [1e-10 1];
lineWidth = 1.5;
markerSize = 6;
%% ---- Fig. 1: BLER validation (proposed scheme) ----
figure('Name','BLER validation (a1=0.2, a2=0.8)'); hold on; grid on;
for s = 1:numScen
    plot(xVals,squeeze(resBase.ana.bler1(1,s,:)),'-', 'Color',colors(s,:),'LineWidth',lineWidth);
    plot(xVals,squeeze(resBase.ana.bler2(1,s,:)),'--','Color',colors(s,:),'LineWidth',lineWidth);
    plot(xVals,squeeze(resBase.sim.bler1(1,s,:)),'o','Color',colors(s,:),'MarkerSize',markerSize);
    plot(xVals,squeeze(resBase.sim.bler2(1,s,:)),'s','Color',colors(s,:),'MarkerSize',markerSize);
end
set(gca,'YScale','log'); ylim(blerLim); xlabel(xLabel); ylabel('Average BLER');
title('BLER validation: Proposed FD scheme (a1=0.2, a2=0.8)');
hLeg = gobjects(0); labels = {};
for s = 1:numScen
    hLeg(end+1) = plot(nan,nan,'-','Color',colors(s,:),'LineWidth',lineWidth); %#ok<SAGROW>
    labels{end+1} = regimeNames{s};                                           %#ok<SAGROW>
end
hLeg(end+1) = plot(nan,nan,'k-', 'LineWidth',lineWidth); labels{end+1} = 'Analysis, UE1';
hLeg(end+1) = plot(nan,nan,'k--','LineWidth',lineWidth); labels{end+1} = 'Analysis, UE2';
hLeg(end+1) = plot(nan,nan,'ko','MarkerSize',markerSize); labels{end+1} = 'Simulation, UE1';
hLeg(end+1) = plot(nan,nan,'ks','MarkerSize',markerSize); labels{end+1} = 'Simulation, UE2';
legend(hLeg,labels,'Location','southwest');
%% ---- Fig. 2: EWSAoI validation, all schemes ----
figure('Name','EWSAoI validation'); hold on; grid on;
for s = 1:numScen
    for k = 1:numSchemes
        plot(xVals,squeeze(resBase.ana.aoi(k,s,:)),lineStyles{s},'Color',colors(k,:),'LineWidth',lineWidth);
        plot(xVals,squeeze(resBase.sim.aoi(k,s,:)),markers{k},'Color',colors(k,:),'MarkerSize',markerSize);
    end
end
ylim(aoiLim); xlabel(xLabel); ylabel('EWSAoI');
title('EWSAoI validation (a1=0.2, a2=0.8)');
mkLegend(colors(1:numSchemes,:),schemeNames,[],lineStyles(1:numScen),regimeNames,true,'bestoutside');
%% ---- Fig. 3: average BLER of UE1, all schemes ----
groupUE1 = {1,'VLC (FD, HD, VLC-only, no relay)'; 3,'RF-only'};
figure('Name','UE1 BLER, all schemes'); hold on; grid on;
for s = 1:numScen
    for j = 1:size(groupUE1,1)
        k = groupUE1{j,1};
        plot(xVals,squeeze(resBase.ana.bler1(k,s,:)),[lineStyles{s} markers{k}], ...
             'Color',colors(k,:),'LineWidth',lineWidth,'MarkerSize',5);
    end
end
set(gca,'YScale','log'); ylim(blerLim); xlabel(xLabel); ylabel('UE1 average BLER');
title('Average BLER of UE1, all schemes');
mkLegend(colors([groupUE1{:,1}],:),groupUE1(:,2)',markers([groupUE1{:,1}]), ...
         lineStyles(1:numScen),regimeNames,false,'southwest');
%% ---- Fig. 4: average BLER of UE2, all schemes ----
groupUE2 = {1,'Proposed FD / HD'; 3,'RF-only'; 4,'VLC-only'; 5,'No relay'};
figure('Name','UE2 BLER, all schemes'); hold on; grid on;
for s = 1:numScen
    for j = 1:size(groupUE2,1)
        k = groupUE2{j,1};
        plot(xVals,squeeze(resBase.ana.bler2(k,s,:)),[lineStyles{s} markers{k}], ...
             'Color',colors(k,:),'LineWidth',lineWidth,'MarkerSize',5);
    end
end
set(gca,'YScale','log'); ylim(blerLim); xlabel(xLabel); ylabel('UE2 average BLER');
title('Average BLER of UE2, all schemes');
mkLegend(colors([groupUE2{:,1}],:),groupUE2(:,2)',markers([groupUE2{:,1}]), ...
         lineStyles(1:numScen),regimeNames,false,'southwest');
%% ---- Fig. 5: EWSAoI of all schemes (analysis) ----
figure('Name','EWSAoI, all schemes'); hold on; grid on;
for s = 1:numScen
    for k = 1:numSchemes
        plot(xVals,squeeze(resBase.ana.aoi(k,s,:)),[lineStyles{s} markers{k}], ...
             'Color',colors(k,:),'LineWidth',lineWidth,'MarkerSize',5);
    end
end
ylim(aoiLim); xlabel(xLabel); ylabel('EWSAoI');
title('EWSAoI of all models under different turbulence regimes');
mkLegend(colors(1:numSchemes,:),schemeNames,markers(1:numSchemes), ...
         lineStyles(1:numScen),regimeNames,false,'bestoutside');
%% ---- Fig. 6: effect of power allocation on EWSAoI (proposed scheme) ----
figure('Name','power allocation'); hold on; grid on;
for s = 1:numScen
    plot(xVals,squeeze(resBase.ana.aoi(1,s,:)),lineStyles{s},'Color',colors(1,:),'LineWidth',lineWidth);
    plot(xVals,squeeze(resBase.sim.aoi(1,s,:)),'o','Color',colors(1,:),'MarkerSize',markerSize);
    plot(xVals,squeeze(resAlt.ana.aoi(1,s,:)), lineStyles{s},'Color',colors(2,:),'LineWidth',lineWidth);
    plot(xVals,squeeze(resAlt.sim.aoi(1,s,:)), 's','Color',colors(2,:),'MarkerSize',markerSize);
end
set(gca,'YScale','log'); xlabel(xLabel); ylabel('EWSAoI');
title('Effect of power allocation on EWSAoI, proposed FD scheme');
mkLegend(colors(1:2,:),{'a_1=0.2, a_2=0.8','a_1=0.4, a_2=0.6'},[], ...
         lineStyles(1:numScen),regimeNames,true,'northeast');
%% ---------------- Legend helper ----------------
function mkLegend(colors,colorNames,colorMarkers,styles,styleNames,showSim,location)
    hLeg = gobjects(0); labels = {};
    for i = 1:numel(colorNames)
        if isempty(colorMarkers), style = '-'; else, style = ['-' colorMarkers{i}]; end
        hLeg(end+1) = plot(nan,nan,style,'Color',colors(i,:),'LineWidth',1.5,'MarkerSize',5); %#ok<AGROW>
        labels{end+1} = colorNames{i};                                                         %#ok<AGROW>
    end
    for i = 1:numel(styleNames)
        hLeg(end+1) = plot(nan,nan,styles{i},'Color','k','LineWidth',1.5); %#ok<AGROW>
        labels{end+1} = styleNames{i};                                     %#ok<AGROW>
    end
    if showSim
        hLeg(end+1) = plot(nan,nan,'ko','MarkerSize',6);
        labels{end+1} = 'Simulation (markers)';
    end
    legend(hLeg,labels,'Location',location);
end
%% ======================= Local functions =======================
function res = runAll(params,a1,a2)
    d1 = params.d1;  d2 = params.d2;  d3 = params.d3;  phi = params.phi;
    P_dBm = params.P_dBm;  Prel = params.Prel;  sv2 = params.sv2;  sr2 = params.sr2;
    Theta = params.Theta;  PsiFOV = params.PsiFOV;  Apd = params.Apd;
    nc = params.nc;  Ts = params.Ts;  scenarios = params.scenarios;
    N = params.N;  m = params.m;  M = params.M;  mHD = params.mHD;
    w = params.w;  Nmc = params.Nmc;  rsi_dB = params.rsi_dB;

    rng(1);                                           
    numScen = numel(scenarios);  numP = numel(P_dBm);  numSchemes = 5;
    res.schemeNames = {'Proposed FD','HD','RF-only FD','VLC-only FD','No relay'};
    chi = a2/a1;
    gcqFD = makeGcq(N,m,M,chi);    gcqHD = makeGcq(N,mHD,M,chi);   % GCQ constants
    blerFD = makeBler(N,m);        blerHD = makeBler(N,mHD);       % exact BLER
    fprintf('\n== a1=%.2f a2=%.2f: omega=%.4f v=%.4f u=%.4f chi=%.2f omega*(u-v)=%.6f\n', ...
            a1,a2,gcqFD.slope,gcqFD.v,gcqFD.u,chi,gcqFD.slope*(gcqFD.u-gcqFD.v));
    % Lambertian gain (theta = psi = 0)
    lambOrder = -log(2)/log(cos(Theta));
    concGain = nc^2/sin(PsiFOV)^2;
    lambGain = @(d) (lambOrder+1)*Apd/(2*pi*d^2)*Ts*concGain;
    hL1 = lambGain(d1);  hL2 = lambGain(d2);  hL3 = lambGain(d3);
    % RF mean power gains (normalized path loss)
    mu1 = d1^-phi;  mu2 = d2^-phi;  mu3 = d3^-phi;
    relayRate = sr2/(Prel*mu3);                    
    rsiPower  = Prel*10^(rsi_dB/10);               % mean RSI power at UE1 (RF-only)
    relayPdf  = @(t) relayRate*exp(-relayRate*t);
    fprintf('hL1=%.3e hL2=%.3e hL3=%.3e | RF relay-link mean SNR = %.1f dB | mean RSI = %.1f dBm\n', ...
            hL1,hL2,hL3,10*log10(Prel*mu3/sr2),10*log10(rsiPower/1e-3));
    Pmin = 1e-3*10^(P_dBm(1)/10);  Pmax = 1e-3*10^(P_dBm(end)/10);
    fprintf('RF-only: RSI-to-noise = %.1f dB | AP-UE1 RF mean SNR at P=%d/%d dBm = %.1f / %.1f dB | AP-UE2 RF mean SNR = %.1f / %.1f dB\n', ...
            10*log10(rsiPower/sr2),P_dBm(1),P_dBm(end),10*log10(Pmin*mu1/sr2),10*log10(Pmax*mu1/sr2), ...
            10*log10(Pmin*mu2/sr2),10*log10(Pmax*mu2/sr2));
    res.ana.bler1 = zeros(numSchemes,numScen,numP);
    res.ana.bler2 = res.ana.bler1;
    res.ana.aoi   = res.ana.bler1;
    res.sim = res.ana;
    for s = 1:numScen
        alpha = scenarios(s).alpha;  beta = scenarios(s).beta;
        [cdfGG,hGrid,hPdf] = gammaGammaCdf(alpha,beta);
        relaySnrGrid = Prel*(hL3*hGrid).^2/sv2;        % VLC relay SNR on the h grid
        drawGG  = @() gamrnd(alpha,1/alpha,Nmc,1).*gamrnd(beta,1/beta,Nmc,1);
        gVLC1 = (hL1*drawGG()).^2;  gVLC2 = (hL2*drawGG()).^2;  gVLC3 = (hL3*drawGG()).^2;
        drawExp = @() -log(rand(Nmc,1));
        gRF1 = drawExp()*mu1;  gRF2 = drawExp()*mu2;  gRF3 = drawExp()*mu3;   % RF: AP-UE1, AP-UE2, UE1-UE2
        gRSI = rsiPower*drawExp();                     % Rayleigh RSI power at UE1, one draw per slot
        for ip = 1:numP
            P = 1e-3*10^(P_dBm(ip)/10);
            %% ---------- Analysis ----------
            cdf12 = @(x) cdfVLC(x,cdfGG,sv2,P,hL1,a1,a2,chi);        
            cdf22 = @(x) cdfVLC(x,cdfGG,sv2,P,hL2,a1,a2,chi);       
            cdf11 = @(x) cdfGG(sqrt(sv2*x./(a1*P*hL1^2)));          
            cdfRelayRF = @(x) convolveCdf(x,cdf22,relayPdf);         
            [bler1,bler2,bler22] = analyze(cdf12,cdf11,cdf22,cdfRelayRF,gcqFD);
            res.ana.bler1(1,s,ip) = bler1;  res.ana.bler2(1,s,ip) = bler2;      % proposed FD
            res.ana.aoi(1,s,ip) = w(1)/(1-bler1) + w(2)*(2-bler2)/(1-bler2);    % EWSAoI
            % HD (own blocklength per phase; identical to FD when mHD = m)
            if mHD == m
                hd1 = bler1;  hd2 = bler2;
            else
                [hd1,hd2] = analyze(cdf12,cdf11,cdf22,cdfRelayRF,gcqHD);
            end
            res.ana.bler1(2,s,ip) = hd1;  res.ana.bler2(2,s,ip) = hd2;
            res.ana.aoi(2,s,ip) = w(1)*(1.5+0.5*hd1)/(1-hd1) + w(2)*(2.5-0.5*hd2)/(1-hd2);

            % no relay
            res.ana.bler1(5,s,ip) = bler1;  res.ana.bler2(5,s,ip) = bler22;
            res.ana.aoi(5,s,ip) = w(1)/(1-bler1) + w(2)/(1-bler22);

            % RF-only FD
            cdfRF12 = @(x) cdfWithRSI(x,sr2,P,mu1,a1,a2,chi,rsiPower);
            cdfRF22 = @(x) cdfNoRSI(x,sr2,P,mu2,a1,a2,chi);
            cdfRF11 = @(x) 1-exp(-sr2*x./(a1*P*mu1))./(1+x*rsiPower./(a1*P*mu1));
            [rf1,rf2] = analyze(cdfRF12,cdfRF11,cdfRF22,@(x) convolveCdf(x,cdfRF22,relayPdf),gcqFD);
            res.ana.bler1(3,s,ip) = rf1;  res.ana.bler2(3,s,ip) = rf2;
            res.ana.aoi(3,s,ip) = w(1)/(1-rf1) + w(2)*(2-rf2)/(1-rf2);

            % VLC-only FD (with VLC relay link)
            [vlc1,vlc2] = analyze(cdf12,cdf11,cdf22,@(x) convolveVLC(x,cdf22,hGrid,hPdf,relaySnrGrid),gcqFD);
            res.ana.bler1(4,s,ip) = vlc1;  res.ana.bler2(4,s,ip) = vlc2;
            res.ana.aoi(4,s,ip) = w(1)/(1-vlc1) + w(2)*(2-vlc2)/(1-vlc2);

            %% ---------- Monte Carlo ----------
            sinr12 = a2*P*gVLC1./(a1*P*gVLC1+sv2);
            sinr11 = a1*P*gVLC1/sv2;
            sinr22 = a2*P*gVLC2./(a1*P*gVLC2+sv2);
            err12 = blerFD(sinr12);  err11 = blerFD(sinr11);  
            err22 = blerFD(sinr22);
            errRelay    = blerFD(sinr22+Prel*gRF3/sr2);        
            errVLCrelay = blerFD(sinr22+Prel*gVLC3/sv2);  

            % RF-only
            sinrRF12 = a2*P*gRF1./(a1*P*gRF1+sr2+gRSI);
            sinrRF11 = a1*P*gRF1./(sr2+gRSI);
            sinrRF22 = a2*P*gRF2./(a1*P*gRF2+sr2);
            errRF12 = blerFD(sinrRF12);  errRF11 = blerFD(sinrRF11);  errRF22 = blerFD(sinrRF22);
            errRFrelay = blerFD(sinrRF22+Prel*gRF3/sr2);

            % HD blocklength
            errHD12 = blerHD(sinr12);  errHD11 = blerHD(sinr11);  errHD22 = blerHD(sinr22);
            errHDrelay = blerHD(sinr22+Prel*gRF3/sr2);
            [aoi,bl1,bl2] = simulateFD(err12,err11,err22,errRelay,w);
            res.sim.aoi(1,s,ip) = aoi;  res.sim.bler1(1,s,ip) = bl1;  res.sim.bler2(1,s,ip) = bl2;
            [aoi,bl1,bl2] = simulateHD(errHD12,errHD11,errHD22,errHDrelay,w);
            res.sim.aoi(2,s,ip) = aoi;  res.sim.bler1(2,s,ip) = bl1;  res.sim.bler2(2,s,ip) = bl2;
            [aoi,bl1,bl2] = simulateFD(errRF12,errRF11,errRF22,errRFrelay,w);
            res.sim.aoi(3,s,ip) = aoi;  res.sim.bler1(3,s,ip) = bl1;  res.sim.bler2(3,s,ip) = bl2;
            [aoi,bl1,bl2] = simulateFD(err12,err11,err22,errVLCrelay,w);
            res.sim.aoi(4,s,ip) = aoi;  res.sim.bler1(4,s,ip) = bl1;  res.sim.bler2(4,s,ip) = bl2;
            [aoi,bl1,bl2] = simulateNoRelay(err12,err11,err22,w);
            res.sim.aoi(5,s,ip) = aoi;  res.sim.bler1(5,s,ip) = bl1;  res.sim.bler2(5,s,ip) = bl2;
        end
        for k = 1:numSchemes
            aoiAna = squeeze(res.ana.aoi(k,s,:));  aoiSim = squeeze(res.sim.aoi(k,s,:));
            ok = isfinite(aoiAna);
            fprintf('%-9s %-12s max rel gap, EWSAoI analysis vs MC: %.2f %% (finite points: %d/%d)\n', ...
                    scenarios(s).name,res.schemeNames{k}, ...
                    100*max([0; abs(aoiAna(ok)-aoiSim(ok))./aoiAna(ok)]),nnz(ok),numel(aoiAna));
        end
        for ue = 1:2      % proposed-scheme BLER gap, only where the MC resolves it (> 1e-5)
            if ue == 1
                blerAna = squeeze(res.ana.bler1(1,s,:));  blerSim = squeeze(res.sim.bler1(1,s,:));
            else
                blerAna = squeeze(res.ana.bler2(1,s,:));  blerSim = squeeze(res.sim.bler2(1,s,:));
            end
            ok = blerSim > 1e-5;
            fprintf('%-9s UE%d BLER (>1e-5): max rel gap analysis vs MC %.1f %%\n', ...
                    scenarios(s).name,ue,100*max([0; abs(blerAna(ok)-blerSim(ok))./blerSim(ok)]));
        end
    end
end
function gcq = makeGcq(N,m,M,chi)                   % GCQ constant
    R = N/m;
    center = 2^R-1;                                 % Omega
    slope  = sqrt(m)/sqrt(2*pi*(2^(2*R)-1));        % omega (w)
    k = (1:M)';
    gcq = struct('chi',chi,'slope',slope,'center',center, ...
                 'v',center-1/(2*slope),'u',center+1/(2*slope),'M',M, ...
                 'node',cos((2*k-1)*pi/(2*M)));
    gcq.zeta = sqrt(1-gcq.node.^2);
end
function f = makeBler(N,m)                          % BLER approximation 
    R = N/m;
    f = @(g) 0.5*erfc(((log2(1+g)-R)./sqrt(max(-expm1(-2*log1p(g)),1e-300)*log2(exp(1))^2/m))/sqrt(2));
end
function [bler1,bler2,bler22] = analyze(cdf12,cdf11,cdf22,cdfRelay,gcq)
    bler12 = averageBler(cdf12,gcq.chi,gcq);                    % (25)-(28)
    bler11 = averageBler(cdf11,Inf,gcq);                        % (23)
    bler22 = averageBler(cdf22,gcq.chi,gcq);                    % (29)
    blerRelay = averageBler(@(x) arrayfun(cdfRelay,x),Inf,gcq); % (33)
    bler1 = bler12+(1-bler12)*bler11;                           % (13)
    bler2 = bler12*bler22+(1-bler12)*blerRelay;                 % (14)
end
function bler = averageBler(cdf,chi,gcq)
    if chi <= gcq.v
        bler = 1;
    elseif chi < gcq.u
        valueAtChi = 0.5-gcq.slope*(chi-gcq.center);
        xq = (chi-gcq.v)/2*gcq.node+(chi+gcq.v)/2;
        bler = valueAtChi+gcq.slope*pi*(chi-gcq.v)/(2*gcq.M)*sum(gcq.zeta.*cdf(xq));
    else
        xq = (gcq.u-gcq.v)/2*gcq.node+(gcq.u+gcq.v)/2;
        bler = gcq.slope*pi*(gcq.u-gcq.v)/(2*gcq.M)*sum(gcq.zeta.*cdf(xq));
    end
end
function y = convolveCdf(x,cdfA,pdfB)               
    y = integral(@(t) cdfA(x-t).*pdfB(t),0,x,'RelTol',1e-6,'AbsTol',1e-30);
end
function y = convolveVLC(x,cdf22,hGrid,hPdf,relaySnr)   % (31) with a Gamma-Gamma VLC relay SNR
    idx = relaySnr < x;
    if nnz(idx) < 2, y = 0; return; end
    y = trapz(hGrid(idx),cdf22(x-relaySnr(idx)).*hPdf(idx));
end
function y = cdfVLC(x,cdfGG,sv2,P,hL,a1,a2,chi)     % (21)/(24)
    y = ones(size(x));  idx = x < chi;
    y(idx) = cdfGG(sqrt(sv2*x(idx)./(P*hL^2*(a2-a1*x(idx)))));
end
function y = cdfNoRSI(x,noise,P,mu,a1,a2,chi)       % RF (Rayleigh) version of (24), no RSI
    y = ones(size(x));  idx = x < chi;
    y(idx) = 1-exp(-noise*x(idx)./(P*mu*(a2-a1*x(idx))));
end
function y = cdfWithRSI(x,noise,P,mu,a1,a2,chi,rsiPower)   % RF-only UE1
    y = ones(size(x));  idx = x < chi;
    scale = P*mu*(a2-a1*x(idx));
    y(idx) = 1-exp(-noise*x(idx)./scale)./(1+x(idx)*rsiPower./scale);
end
function [cdf,hGrid,hPdf] = gammaGammaCdf(alpha,beta)      % CDF and PDF grid of (17)
    hGrid = [0; logspace(-8,log10(40),40000)'];
    logConst = log(2)+0.5*(alpha+beta)*log(alpha*beta)-gammaln(alpha)-gammaln(beta);
    arg = 2*sqrt(alpha*beta*hGrid(2:end));
    logBessel = log(besselk(alpha-beta,arg,1))-arg;
    hPdf = [0; exp(logConst+(0.5*(alpha+beta)-1)*log(hGrid(2:end))+logBessel)];
    cdfValues = cumtrapz(hGrid,hPdf);
    fprintf('Gamma-Gamma (%.1f,%.1f): CDF(end)=%.6f (should be ~1)\n',alpha,beta,cdfValues(end));
    cdf = @(h) evalCdf(h,hGrid,cdfValues);
end
function y = evalCdf(h,hGrid,cdfValues)
    y = interp1(hGrid,cdfValues,h,'pchip');
    y = min(max(y,0),1);  y(h<=0) = 0;  y(h>=hGrid(end)) = 1;
end
function y = steadyStateMean(x)                     %mean after discarding the first 1000 slots (initial transient)
    y = mean(x(1001:end));
end
function [aoi,bler1,bler2] = simulateFD(err12,err11,err22,errRelay,w)   % slot-level FD AoI, (9)-(10)
    n = numel(err12);  t = (1:n)';
    ue1DecodesX2 = rand(n,1) > err12;
    update1 = ue1DecodesX2 & (rand(n,1) > err11);                       % x1 after SIC
    update2 = (ue1DecodesX2 & (rand(n,1) > errRelay)) | (~ue1DecodesX2 & (rand(n,1) > err22));
    aoi = steadyStateMean(w(1)*(t-cummax(t.*update1)+1) + w(2)*(t-cummax(t.*update2)+2));
    bler1 = mean(1-(1-err12).*(1-err11));
    bler2 = mean(err12.*err22+(1-err12).*errRelay);
end
function [aoi,bler1,bler2] = simulateHD(err12,err11,err22,errRelay,w)   % slot-by-slot HD
    n = numel(err12);
    ue1DecodesX2 = rand(n,1) > err12;
    update1 = ue1DecodesX2 & (rand(n,1) > err11);
    update2 = (ue1DecodesX2 & (rand(n,1) > errRelay)) | (~ue1DecodesX2 & (rand(n,1) > err22));
    T = 2*n;  t = (1:T)';
    updateSlots1 = zeros(T,1);  updateSlots1(1:2:T) = update1;           
    updateSlots2 = zeros(T,1);  updateSlots2(2:2:T) = update2;           
    aoi = steadyStateMean(w(1)*(t-cummax(t.*updateSlots1)+1) + w(2)*(t-cummax(t.*updateSlots2)+2));
    bler1 = mean(1-(1-err12).*(1-err11));
    bler2 = mean(err12.*err22+(1-err12).*errRelay);
end
function [aoi,bler1,bler2] = simulateNoRelay(err12,err11,err22,w)       % no relay: UE2 AoI resets to 1
    n = numel(err12);  t = (1:n)';
    ue1DecodesX2 = rand(n,1) > err12;
    update1 = ue1DecodesX2 & (rand(n,1) > err11);
    update2 = rand(n,1) > err22;
    aoi = steadyStateMean(w(1)*(t-cummax(t.*update1)+1) + w(2)*(t-cummax(t.*update2)+1));
    bler1 = mean(1-(1-err12).*(1-err11));
    bler2 = mean(err22);
end