function fd_co_noma_aoi()
%FD_CO_NOMA_AOI  AoI in FD cooperative mixed VLC/RF NOMA networks.
%
%   Revised version (review of December 12, 2026). Changes from the
%   original script:
%     1. Geometry: the LED is at height H and each user at a horizontal
%        distance r_i; irradiance and incidence angles are computed, and a
%        user outside the field of view receives no VLC signal.
%     2. RF links: free-space reference path loss at d0 = 1 m and fc, and
%        RF noise from bandwidth and noise figure.
%     3. Line-of-sight blockage of the AP-UE2 VLC link with probability pb;
%        the relay-only BLER (31) now enters the analysis.
%     4. Exact BLER of UE1: both SIC stages are averaged jointly over the
%        same channel (no product approximation).
%     5. Fair baselines: Prel counted in the power of plain NOMA; RF-only
%        compared at equal mean SNR of the AP-UE1 link; self-interference
%        suppression is a parameter.
%     6. Power limited to 40 dBm; simulated BLER plotted only above 1e-5.
%     7. Figures A-F of the revised Section IV, white background, no titles.
%
%   Runs in MATLAB and in GNU Octave (with the statistics package).

if exist('OCTAVE_VERSION','builtin')
    pkg load statistics;
    if isempty(getenv('DISPLAY')), graphics_toolkit('gnuplot'); set(0, 'defaultfigurevisible', 'off'); end
end
close all;

%% ---------------- Parameters ----------------
p.H      = 3;                 % LED height above the receivers (m)
p.r1     = 0.5;               % horizontal distance of UE1 from the LED (m)
p.r2     = 1.6;               % horizontal distance of UE2 (near the FOV edge)
p.d3     = abs(p.r2 - p.r1);  % UE1-UE2 distance (users on one line) (m)
p.Theta  = 15*pi/180;         % LED semi-angle at half power
p.PsiFOV = 30*pi/180;         % photodetector field of view
p.Apd    = 1e-4;              % photodetector area (m^2)
p.nc     = 1.5;               % refractive index of the concentrator
p.Ts     = 0.9;               % optical filter gain
p.sv2    = 1e-3*10^(-84/10);  % VLC noise variance (W)
p.fc     = 2.4e9;             % RF carrier frequency (Hz)
p.phi    = 3;                 % RF path-loss exponent beyond d0
p.B      = 20e6;              % RF bandwidth (Hz)
p.NF     = 10;                % RF receiver noise figure (dB)
p.Prel   = 1e-3*10^(-20/10);  % relay transmit power (W)
p.SIsupp_dB = 90;             % RF self-interference suppression (RF-only)
p.N = 80;  p.m = 100;  p.M = 30;  p.mHD = p.m;   % bits, channel uses, GCQ
p.w   = [0.5 0.5];            % EWSAoI weights
p.Nmc = 1e6;                  % Monte Carlo slots
p.scen = struct('name',{'Weak','Moderate','Strong'}, ...
                'alpha',{8.1,4.2,2.2},'beta',{4,3,2});   % Gamma-Gamma
p.defScen = 1;                % default regime: weak (physical over 3 m)

P_dBm  = 0:2:40;              % AP electrical (VLC) power
pbDef  = 0.3;                 % default blockage probability
PfixB  = 15;                  % power for the p_b, SI and Prel sweeps (dBm)
a1Def  = 0.2;

p = deriveLinks(p);
printLinks(p);

%% ---- Fig. A: BLER validation, all regimes ----
res = struct();
for s = 1:numel(p.scen)
    G = ggSetup(p, s);
    for ip = 1:numel(P_dBm)
        P = dbm2w(P_dBm(ip));
        core = analysisCore(p, G, P, a1Def, 1-a1Def);
        ana  = combine(core, pbDef, p.w);
        mc   = monteCarlo(p, G, P, a1Def, 1-a1Def, pbDef);
        res.ana(s,ip) = ana;  res.mc(s,ip) = mc;
    end
end
cols = lines(5);
fA = newFig();
for s = 1:numel(p.scen)
    b1 = arrayfun(@(x) x.bler1(1), res.ana(s,:));  b2 = arrayfun(@(x) x.bler2(1), res.ana(s,:));
    m1 = arrayfun(@(x) x.bler1(1), res.mc(s,:));   m2 = arrayfun(@(x) x.bler2(1), res.mc(s,:));
    semilogy(P_dBm, b1, '-',  'Color', cols(s,:), 'LineWidth', 1.5); hold on;
    semilogy(P_dBm, b2, '--', 'Color', cols(s,:), 'LineWidth', 1.5);
    k = m1 > 1e-5;  semilogy(P_dBm(k), m1(k), 'o', 'Color', cols(s,:));
    k = m2 > 1e-5;  semilogy(P_dBm(k), m2(k), 's', 'Color', cols(s,:));
end
grid on; ylim([1e-6 1]); xlabel('P (dBm)'); ylabel('Average BLER');
legend(proxy({'k-','k--','ko','ks'}, cols(1:3,:)), ...
       [{p.scen.name}, {'Analysis, UE1','Analysis, UE2','Simulation, UE1','Simulation, UE2'}], ...
       'Location','southwest');
saveFig(fA, 'figA_bler_validation.png');

%% ---- Fig. C: EWSAoI versus P, default regime, p_b = pbDef ----
s = p.defScen;
fC = newFig();
for k = 1:5
    a = arrayfun(@(x) x.aoi(k), res.ana(s,:));  m = arrayfun(@(x) x.aoi(k), res.mc(s,:));
    plot(P_dBm, a, '-', 'Color', cols(k,:), 'LineWidth', 1.5); hold on;
    plot(P_dBm(1:2:end), m(1:2:end), markerOf(k), 'Color', cols(k,:));
end
grid on; xlabel('P (dBm)'); ylabel('EWSAoI');
legend(proxy(markersOf(), cols), schemeNames(), 'Location', 'northeast');
saveFig(fC, 'figC_ewsaoi_vs_P.png');
aP = arrayfun(@(x) x.aoi(1), res.ana(s,:));  aN = arrayfun(@(x) x.aoi(5), res.ana(s,:));
k = find(aN < aP, 1);
if isempty(k), fprintf('Fig. C: the proposed scheme beats no relay at every P\n');
else, fprintf('Fig. C: no relay beats the proposed scheme from P = %d dBm (p_b = %.1f)\n', P_dBm(k), pbDef); end
fprintf('Fig. C: EWSAoI analysis vs simulation, max relative gap %.2f %%\n', ...
    100*max(abs(aP - arrayfun(@(x) x.aoi(1), res.mc(s,:)))./aP));

%% ---- Fig. B: EWSAoI versus p_b at P = PfixB ----
pbs = 0:0.1:0.9;
G = ggSetup(p, s);  P = dbm2w(PfixB);
core = analysisCore(p, G, P, a1Def, 1-a1Def);
fB = newFig();
A = zeros(5, numel(pbs));  Mc = A;
for j = 1:numel(pbs)
    ana = combine(core, pbs(j), p.w);  A(:,j) = ana.aoi(:);
    mc  = monteCarlo(p, G, P, a1Def, 1-a1Def, pbs(j));  Mc(:,j) = mc.aoi(:);
end
for k = 1:5
    plot(pbs, A(k,:), '-', 'Color', cols(k,:), 'LineWidth', 1.5); hold on;
    plot(pbs, Mc(k,:), markerOf(k), 'Color', cols(k,:));
end
grid on; xlabel('Blockage probability p_b'); ylabel('EWSAoI');
legend(proxy(markersOf(), cols), schemeNames(), 'Location', 'northwest');
saveFig(fB, 'figB_ewsaoi_vs_pb.png');
fprintf('\nFig. B (P = %d dBm): EWSAoI at p_b = 0 / 0.5 / 0.9\n', PfixB);
names = schemeNames();
for k = 1:5
    fprintf('  %-12s %.3f / %.3f / %.3f\n', names{k}, A(k,1), A(k,6), A(k,end));
end

%% ---- Fig. D: EWSAoI versus alpha_1, proposed scheme ----
a1s = 0.05:0.05:0.45;  PD = [5 10 15];
fD = newFig();
for q = 1:numel(PD)
    v = zeros(size(a1s));
    for j = 1:numel(a1s)
        core = analysisCore(p, G, dbm2w(PD(q)), a1s(j), 1-a1s(j));
        ana = combine(core, pbDef, p.w);  v(j) = ana.aoi(1);
    end
    plot(a1s, v, '-o', 'Color', cols(q,:), 'LineWidth', 1.5); hold on;
    [vm, jm] = min(v);
    fprintf('Fig. D: P = %d dBm, best alpha_1 = %.2f (EWSAoI %.3f)\n', PD(q), a1s(jm), vm);
end
grid on; xlabel('\alpha_1'); ylabel('EWSAoI');
legend(arrayfun(@(x) sprintf('P = %d dBm', x), PD, 'UniformOutput', false), 'Location', 'north');
saveFig(fD, 'figD_ewsaoi_vs_alpha1.png');

%% ---- Fig. E: EWSAoI versus SI suppression (RF-only) ----
supp = 30:10:110;  vR = zeros(size(supp));
core = analysisCore(p, G, P, a1Def, 1-a1Def);  ana = combine(core, pbDef, p.w);
for j = 1:numel(supp)
    q = p;  q.SIsupp_dB = supp(j);
    c = analysisCore(q, G, P, a1Def, 1-a1Def);  a = combine(c, pbDef, q.w);  vR(j) = a.aoi(3);
end
fE = newFig();
plot(supp, ana.aoi(1)*ones(size(supp)), '-', 'Color', cols(1,:), 'LineWidth', 1.5); hold on;
plot(supp, vR, '-^', 'Color', cols(3,:), 'LineWidth', 1.5);
grid on; xlabel('Self-interference suppression (dB)'); ylabel('EWSAoI');
legend({'Proposed (no self-interference)','RF-only FD'}, 'Location', 'northeast');
saveFig(fE, 'figE_ewsaoi_vs_SI.png');
fprintf('Fig. E: RF-only EWSAoI at %d / %d dB suppression: %.3f / %.3f (proposed %.3f)\n', ...
    supp(1), supp(end), vR(1), vR(end), ana.aoi(1));

%% ---- Fig. F: EWSAoI versus relay power ----
PrelDbm = -50:5:10;  vF = zeros(size(PrelDbm));
for j = 1:numel(PrelDbm)
    q = p;  q.Prel = dbm2w(PrelDbm(j));  q = deriveLinks(q);
    c = analysisCore(q, G, P, a1Def, 1-a1Def);  a = combine(c, pbDef, q.w);  vF(j) = a.aoi(1);
end
fF = newFig();
plot(PrelDbm, vF, '-o', 'Color', cols(1,:), 'LineWidth', 1.5); hold on;
plot(PrelDbm, ana.aoi(5)*ones(size(PrelDbm)), '--', 'Color', cols(5,:), 'LineWidth', 1.5);
grid on; xlabel('P_{rel} (dBm)'); ylabel('EWSAoI');
legend({'Proposed FD','No relay'}, 'Location', 'northeast');
saveFig(fF, 'figF_ewsaoi_vs_Prel.png');
fprintf('Fig. F: proposed EWSAoI at Prel = %d / %d dBm: %.3f / %.3f (no relay %.3f)\n', ...
    PrelDbm(1), PrelDbm(end), vF(1), vF(end), ana.aoi(5));
end

%% ======================= Model =======================
function p = deriveLinks(p)
% VLC Lambertian gains with angles, RF mean gains with reference path loss
mL = -log(2)/log(cos(p.Theta));
g  = p.nc^2/sin(p.PsiFOV)^2;
lamb = @(d, cth, cps) (mL+1)*p.Apd/(2*pi*d^2) * cth^mL * p.Ts * g * cps;
p.d1 = hypot(p.H, p.r1);  p.d2 = hypot(p.H, p.r2);
c1 = p.H/p.d1;  c2 = p.H/p.d2;
p.hL1 = lamb(p.d1, c1, c1) * (acos(c1) <= p.PsiFOV);
p.hL2 = lamb(p.d2, c2, c2) * (acos(c2) <= p.PsiFOV);
p.hL3 = lamb(p.d3, 1, 1);                       % aligned UE1-UE2 optical link (VLC-only)
PL0 = (3e8/(4*pi*p.fc*1))^2;                     % free-space loss at d0 = 1 m
p.mu1 = PL0*p.d1^-p.phi;  p.mu2 = PL0*p.d2^-p.phi;  p.mu3 = PL0*p.d3^-p.phi;
p.sr2 = 1e-3*10^((-174 + 10*log10(p.B) + p.NF)/10);
p.lambOrder = mL;
end

function printLinks(p)
fprintf('Geometry: d1 = %.2f m, d2 = %.2f m, d3 = %.2f m; angles %.1f / %.1f deg; Lambertian order %.1f\n', ...
    p.d1, p.d2, p.d3, acosd(p.H/p.d1), acosd(p.H/p.d2), p.lambOrder);
fprintf('VLC mean SNR at P = 0 dBm: UE1 %.1f dB, UE2 %.1f dB\n', ...
    10*log10(1e-3*p.hL1^2/p.sv2), 10*log10(1e-3*p.hL2^2/p.sv2));
fprintf('RF noise %.1f dBm; relay-link mean SNR %.1f dB (Prel = %.1f dBm)\n', ...
    10*log10(p.sr2/1e-3), 10*log10(p.Prel*p.mu3/p.sr2), 10*log10(p.Prel/1e-3));
end

function G = ggSetup(p, s)
a = p.scen(s).alpha;  b = p.scen(s).beta;
G.h = [0; logspace(-8, log10(40), 40000)'];
lc  = log(2) + 0.5*(a+b)*log(a*b) - gammaln(a) - gammaln(b);
arg = 2*sqrt(a*b*G.h(2:end));
G.pdf = [0; exp(lc + (0.5*(a+b)-1)*log(G.h(2:end)) + log(besselk(a-b, arg, 1)) - arg)];
G.cdfv = cumtrapz(G.h, G.pdf);
G.cdf = @(x) ggCdf(x, G.h, G.cdfv);
G.alpha = a;  G.beta = b;
end

function y = ggCdf(x, h, c)
y = interp1(h, c, x, 'pchip');  y = min(max(y, 0), 1);
y(x <= 0) = 0;  y(x >= h(end)) = 1;
end

function q = gcqConst(p, m, chi)
R = p.N/m;  q.Om = 2^R - 1;  q.om = sqrt(m)/sqrt(2*pi*(2^(2*R)-1));
q.v = q.Om - 1/(2*q.om);  q.u = q.Om + 1/(2*q.om);  q.chi = chi;  q.M = p.M;
k = (1:p.M)';  q.node = cos((2*k-1)*pi/(2*p.M));  q.zeta = sqrt(1 - q.node.^2);
end

function e = psiLin(g, q)                    % linearized BLER, (19)
e = min(max(0.5 - q.om*(g - q.Om), 0), 1);
end

function e = avgBler(cdf, chi, q)            % (23), (25)-(29)
if chi <= q.v
    e = 1;
elseif chi < q.u
    xq = (chi - q.v)/2*q.node + (chi + q.v)/2;
    e = 0.5 - q.om*(chi - q.Om) + q.om*pi*(chi - q.v)/(2*q.M)*sum(q.zeta.*cdf(xq));
else
    xq = (q.u - q.v)/2*q.node + (q.u + q.v)/2;
    e = q.om*pi*(q.u - q.v)/(2*q.M)*sum(q.zeta.*cdf(xq));   % omega(u-v) = 1
end
end

function core = analysisCore(p, G, P, a1, a2)
% Average BLERs of all links for one power and one power allocation.
chi = a2/a1;  q = gcqConst(p, p.m, chi);  core.q = q;
% UE1, exact joint average of both SIC stages over the same channel (new)
g1 = (p.hL1*G.h).^2;
e12h = psiLin(a2*P*g1./(a1*P*g1 + p.sv2), q);
e11h = psiLin(a1*P*g1/p.sv2, q);
core.e1  = trapz(G.h, (e12h + (1 - e12h).*e11h).*G.pdf);
core.e12 = trapz(G.h, e12h.*G.pdf);
% UE2 direct VLC copy, (24) and (29)
cdf22 = @(x) cdfVLC(x, G.cdf, p.sv2, P, p.hL2, a1, a2, chi);
core.e22 = avgBler(cdf22, chi, q);
% RF relay copy alone, (31), and combined copy, (32)-(34)
lamRF = p.sr2/(p.Prel*p.mu3);
core.e23 = avgBler(@(x) 1 - exp(-lamRF*x), Inf, q);
pdfRF = @(t) lamRF*exp(-lamRF*t);
core.ec  = avgBler(@(x) arrayfun(@(xx) convCdf(xx, cdf22, pdfRF), x), Inf, q);
% VLC-only: optical relay link (optical self-interference neglected)
relaySnr = p.Prel*(p.hL3*G.h).^2/p.sv2;
core.e23v = avgBler(@(x) G.cdf(sqrt(p.sv2*x/(p.Prel*p.hL3^2))), Inf, q);
core.ecv  = avgBler(@(x) arrayfun(@(xx) convVLC(xx, cdf22, G.h, G.pdf, relaySnr), x), Inf, q);
% No relay: Prel added to the AP power (equal total power)
Pn = P + p.Prel;
g1n = (p.hL1*G.h).^2;
e12n = psiLin(a2*Pn*g1n./(a1*Pn*g1n + p.sv2), q);  e11n = psiLin(a1*Pn*g1n/p.sv2, q);
core.e1n  = trapz(G.h, (e12n + (1 - e12n).*e11n).*G.pdf);
core.e22n = avgBler(@(x) cdfVLC(x, G.cdf, p.sv2, Pn, p.hL2, a1, a2, chi), chi, q);
% RF-only FD at equal mean SNR of the AP-UE1 link, RSI from SIsupp_dB
Prf = P*p.hL1^2/p.sv2 * p.sr2/p.mu1;
rsi = p.Prel*10^(-p.SIsupp_dB/10);
[core.e1r, core.e12r] = rfUE1(Prf, p.mu1, rsi, p.sr2, a1, a2, q);
cdfR22 = @(x) cdfRayleighNoma(x, p.sr2, Prf, p.mu2, a1, a2, chi);
core.e22r = avgBler(cdfR22, chi, q);
core.ecr  = avgBler(@(x) arrayfun(@(xx) convCdf(xx, cdfR22, pdfRF), x), Inf, q);
end

function out = combine(c, pb, w)
% BLERs and EWSAoI of the five schemes for blockage probability pb.
% Order: proposed FD, HD, RF-only FD, VLC-only FD, no relay.
b1 = [c.e1, c.e1, c.e1r, c.e1, c.e1n];
b2 = zeros(1,5);
b2(1) = c.e12*(pb + (1-pb)*c.e22) + (1-c.e12)*(pb*c.e23 + (1-pb)*c.ec);
b2(2) = b2(1);
b2(3) = c.e12r*c.e22r + (1-c.e12r)*c.ecr;          % RF is not blocked
b2(4) = c.e12*(pb + (1-pb)*c.e22) + (1-c.e12)*(pb*c.e23v + (1-pb)*c.ecv);
b2(5) = pb + (1-pb)*c.e22n;
aoi = zeros(1,5);
fd  = @(e1, e2) w(1)/(1-e1) + w(2)*(2-e2)/(1-e2);  % UE2 waits for the relayed copy
aoi([1 3 4]) = arrayfun(fd, b1([1 3 4]), b2([1 3 4]));
aoi(2) = w(1)*(1.5+0.5*b1(2))/(1-b1(2)) + w(2)*(2.5-0.5*b2(2))/(1-b2(2));
aoi(5) = w(1)/(1-b1(5)) + w(2)/(1-b2(5));
out.bler1 = b1;  out.bler2 = b2;  out.aoi = aoi;
end

%% ======================= Monte Carlo =======================
function out = monteCarlo(p, G, P, a1, a2, pb)
persistent cache
key = sprintf('%g_%g_%g', G.alpha, G.beta, p.Prel);
if isempty(cache) || ~isfield(cache, 'key') || ~strcmp(cache.key, key)
    rng(1);  n = p.Nmc;
    gg = @() gamrnd(G.alpha, 1/G.alpha, n, 1).*gamrnd(G.beta, 1/G.beta, n, 1);
    cache.key = key;
    cache.g1 = (p.hL1*gg()).^2;  cache.g2 = (p.hL2*gg()).^2;  cache.g3 = (p.hL3*gg()).^2;
    cache.r1 = -log(rand(n,1));  cache.r2 = -log(rand(n,1));  cache.r3 = -log(rand(n,1));
    cache.ri = -log(rand(n,1));  cache.blk = rand(n,1);
    cache.u = rand(n,6);
end
C = cache;  bl = makeBler(p.N, p.m);  blHD = makeBler(p.N, p.mHD);
blocked = C.blk < pb;
s12 = a2*P*C.g1./(a1*P*C.g1 + p.sv2);  s11 = a1*P*C.g1/p.sv2;
s22 = a2*P*C.g2./(a1*P*C.g2 + p.sv2) .* ~blocked;   % blocked direct copy carries nothing
sR  = p.Prel*C.r3*p.mu3/p.sr2;  sV = p.Prel*C.g3/p.sv2;
e12 = bl(s12);  e11 = bl(s11);  e22 = bl(s22);
ecRF = bl(s22 + sR);  ecV = bl(s22 + sV);
Pn = P + p.Prel;
e12n = bl(a2*Pn*C.g1./(a1*Pn*C.g1 + p.sv2));  e11n = bl(a1*Pn*C.g1/p.sv2);
e22n = bl(a2*Pn*C.g2./(a1*Pn*C.g2 + p.sv2) .* ~blocked);
Prf = P*p.hL1^2/p.sv2 * p.sr2/p.mu1;  rsi = p.Prel*10^(-p.SIsupp_dB/10)*C.ri;
gR1 = C.r1*p.mu1;  gR2 = C.r2*p.mu2;
r12 = bl(a2*Prf*gR1./(a1*Prf*gR1 + p.sr2 + rsi));  r11 = bl(a1*Prf*gR1./(p.sr2 + rsi));
r22 = bl(a2*Prf*gR2./(a1*Prf*gR2 + p.sr2));  rc = bl(a2*Prf*gR2./(a1*Prf*gR2 + p.sr2) + sR);
U = C.u;
[A(1), B1(1), B2(1)] = simFD(e12, e11, e22, ecRF, p.w, U);
[A(2), B1(2), B2(2)] = simHD(blHD(s12), blHD(s11), blHD(s22), blHD(s22 + sR), p.w, U);
[A(3), B1(3), B2(3)] = simFD(r12, r11, r22, rc, p.w, U);
[A(4), B1(4), B2(4)] = simFD(e12, e11, e22, ecV, p.w, U);
[A(5), B1(5), B2(5)] = simNoRelay(e12n, e11n, e22n, p.w, U);
out.aoi = A;  out.bler1 = B1;  out.bler2 = B2;
end

function f = makeBler(N, m)                  % normal approximation, (18)
R = N/m;
f = @(g) 0.5*erfc(((log2(1+g) - R)./sqrt(max(-expm1(-2*log1p(g)), 1e-300)*log2(exp(1))^2/m))/sqrt(2));
end

function [aoi, b1, b2] = simFD(e12, e11, e22, ec, w, U)
n = numel(e12);  t = (1:n)';
dec2 = U(:,1) > e12;
up1 = dec2 & (U(:,2) > e11);
up2 = (dec2 & (U(:,3) > ec)) | (~dec2 & (U(:,4) > e22));
aoi = mean(w(1)*(t(1001:end) - cummaxv(t.*up1, 1001) + 1) + w(2)*(t(1001:end) - cummaxv(t.*up2, 1001) + 2));
b1 = mean(1 - (1-e12).*(1-e11));  b2 = mean(e12.*e22 + (1-e12).*ec);
end

function [aoi, b1, b2] = simHD(e12, e11, e22, ec, w, U)
n = numel(e12);
dec2 = U(:,1) > e12;
up1 = dec2 & (U(:,2) > e11);
up2 = (dec2 & (U(:,3) > ec)) | (~dec2 & (U(:,4) > e22));
T = 2*n;  t = (1:T)';  s1 = zeros(T,1);  s2 = s1;
s1(1:2:T) = up1;  s2(2:2:T) = up2;
aoi = mean(w(1)*(t(2001:end) - cummaxv(t.*s1, 2001) + 1) + w(2)*(t(2001:end) - cummaxv(t.*s2, 2001) + 2));
b1 = mean(1 - (1-e12).*(1-e11));  b2 = mean(e12.*e22 + (1-e12).*ec);
end

function [aoi, b1, b2] = simNoRelay(e12, e11, e22, w, U)
n = numel(e12);  t = (1:n)';
up1 = (U(:,1) > e12) & (U(:,2) > e11);
up2 = U(:,5) > e22;
aoi = mean(w(1)*(t(1001:end) - cummaxv(t.*up1, 1001) + 1) + w(2)*(t(1001:end) - cummaxv(t.*up2, 1001) + 1));
b1 = mean(1 - (1-e12).*(1-e11));  b2 = mean(e22);
end

function y = cummaxv(x, k0)                  % running maximum, from index k0 on
y = cummax(x);  y = y(k0:end);
end

%% ======================= CDF helpers =======================
function y = cdfVLC(x, cdfGG, sv2, P, hL, a1, a2, chi)   % (21), (24)
y = ones(size(x));  k = x < chi;
if hL == 0, return; end
y(k) = cdfGG(sqrt(sv2*x(k)./(P*hL^2*(a2 - a1*x(k)))));
end

function y = cdfRayleighNoma(x, noise, P, mu, a1, a2, chi)
y = ones(size(x));  k = x < chi;
y(k) = 1 - exp(-noise*x(k)./(P*mu*(a2 - a1*x(k))));
end

function y = convCdf(x, cdfA, pdfB)          % CDF of a sum, (32)
if x <= 0, y = 0; return; end
y = integral(@(t) cdfA(x - t).*pdfB(t), 0, x, 'RelTol', 1e-6, 'AbsTol', 1e-14);
end

function y = convVLC(x, cdf22, h, pdf, relaySnr)
k = relaySnr < x;
if nnz(k) < 2, y = 0; return; end
y = trapz(h(k), cdf22(x - relaySnr(k)).*pdf(k));
end

function [e1, e12] = rfUE1(P, mu, rsi, noise, a1, a2, q)
% Exact joint UE1 BLER for RF-only: Rayleigh gain g and Rayleigh RSI power I,
% integrated on logarithmic grids (resolves BLER values far below 1e-3).
xg = [0, logspace(-12, log10(60), 3000)];
g  = mu*xg(:);   pg = exp(-xg(:))/mu;
xi = [0, logspace(-8, log10(60), 400)];
I  = rsi*xi;     pI = exp(-xi)/rsi;
s12 = a2*P*g./(a1*P*g + noise + I);
s11 = a1*P*g./(noise + I);
E12 = psiLin(s12, q);  E11 = psiLin(s11, q);
in1  = trapz(g, (E12 + (1 - E12).*E11).*pg, 1);
in12 = trapz(g, E12.*pg, 1);
if rsi > 0
    e1 = trapz(I, in1.*pI);  e12 = trapz(I, in12.*pI);
else
    e1 = in1(1);  e12 = in12(1);
end
end

%% ======================= Plot helpers =======================
function f = newFig()
f = figure('Color', 'w');
end

function saveFig(f, name)
set(findall(f, '-property', 'FontSize'), 'FontSize', 11);
print(f, name, '-dpng', '-r200');
end

function n = schemeNames()
n = {'Proposed FD','HD','RF-only FD','VLC-only FD','No relay'};
end

function m = markersOf()
m = {'-o','-s','-^','-d','-x'};
end

function m = markerOf(k)
mk = {'o','s','^','d','x'};  m = mk{k};
end

function h = proxy(styles, cols)
% Invisible handles for legends (works in MATLAB and Octave)
h = [];
hold on;
for i = 1:size(cols,1)
    h = [h, plot(nan, nan, '-', 'Color', cols(i,:), 'LineWidth', 1.5)]; %#ok<AGROW>
end
if ~isempty(styles) && numel(styles) ~= size(cols,1)
    for i = 1:numel(styles)
        h = [h, plot(nan, nan, styles{i}, 'Color', 'k', 'LineWidth', 1.5)]; %#ok<AGROW>
    end
else
    for i = 1:numel(styles)
        set(h(i), 'Marker', styles{i}(end));
    end
end
end

function P = dbm2w(x)
P = 1e-3*10.^(x/10);
end
