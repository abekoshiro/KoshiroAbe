%% ============================================================
%  plot_timevarying_cir.m
%  海面時変チャネルの【時変インパルス応答 h(τ;t)】を遅延-時間マップで可視化。
%  （Kida2026 Fig.14 相当: 横軸=遅延, 縦軸=時間[s], 色=パワー[dB]）
%
%  送受固定・海面のみ時変のシナリオ:
%    8枚スナップショット（1波周期を8位相で刻んだ海面）を波位相で補間し、
%    時刻 t → 波位相 φ(t)=2π·mod(t,T_wave)/T_wave でCIRを連続化。
%    → 直達・海底反射パスは「縦の直線」（静止）、
%      海面反射パスは「時間方向に揺れる/明滅」（時変）として見える。
%
%  依存: read_arrivals_asc.m
%  前提: JamTank_Arr_wave01..08.arr（run_wave_bellhop 済み）
% ============================================================
arr_base = 'JamTank_Arr'; n_snap = 8;

%% ==== ★パラメータ ====
f_wave  = 1.0;  T_wave = 1/f_wave;    % 造波機周波数[Hz]→波周期
Rs=5000; Sps=16; Fs=Rs*Sps; Lfrac=16; % 信号系（CIR構築用）
idx_sd  = 1;                          % 音源
ch_plot = 0;                          % 可視化する受信機（0=エネルギー最大を自動選択）
T_show  = T_wave;                     % 表示する時間長[s]（既定=1波周期）
Nt      = 400;                        % 時間方向の分解能
dyn     = 30;                         % 表示ダイナミックレンジ[dB]
delay_unit = 'ms';                    % 'ms' または 'symbol'（Fig.14はsymbol）

%% ==== 全スナップショット読込 ====
Arr_all=cell(n_snap,1);
for k=1:n_snap
    fk=sprintf('%s_wave%02d.arr',arr_base,k);
    if ~isfile(fk), error('見つかりません: %s （先に run_wave_bellhop.m）',fk); end
    [Arr_all{k},~]=read_arrivals_asc(fk);
end
Nrr=size(Arr_all{1},1); Nrz=size(Arr_all{1},2); NUM_RX=Nrr*Nrz;
ch_rr=zeros(NUM_RX,1); ch_rz=zeros(NUM_RX,1); cc=0;
for irr=1:Nrr, for irz=1:Nrz, cc=cc+1; ch_rr(cc)=irr; ch_rz(cc)=irz; end, end

%% ==== 共通最小遅延・CIR長（全スナップ共通）====
gmin=inf; Lmax=0;
for k=1:n_snap, for ch=1:NUM_RX
    d=real(Arr_all{k}(ch_rr(ch),ch_rz(ch),idx_sd).delay); d=d(d>0);
    if ~isempty(d), gmin=min(gmin,min(d)); end
end, end
for k=1:n_snap, for ch=1:NUM_RX
    d=real(Arr_all{k}(ch_rr(ch),ch_rz(ch),idx_sd).delay); d=d(d>0)-gmin; d=d(d>=0);
    if ~isempty(d), Lmax=max(Lmax,round(max(d)*Fs)+1); end
end, end
Lh=Lmax+2*Lfrac+4;

%% ==== 受信機ごとのスナップショットCIR（Lh×n_snap）を構築 ====
buildH=@(ch) build_snapH(Arr_all,ch_rr,ch_rz,idx_sd,ch,n_snap,gmin,Fs,Lfrac,Lh);

if ch_plot<=0   % エネルギー最大の受信機を自動選択
    best=-inf; ch_plot=1;
    for ch=1:NUM_RX
        H=buildH(ch); e=sum(abs(H(:)).^2);
        if e>best, best=e; ch_plot=ch; end
    end
    fprintf('エネルギー最大の受信機 ch=%d を自動選択\n', ch_plot);
end
Hcir = buildH(ch_plot);

%% ==== 時変インパルス応答 h(τ;t) を時間方向に連続化 ====
t = linspace(0, T_show, Nt);
H = zeros(Lh, Nt);
for i=1:Nt
    phi = 2*pi*mod(t(i),T_wave)/T_wave;
    H(:,i) = cir_at_phase(Hcir, phi, n_snap);
end

%% ==== 遅延軸・パワー[dB] ====
samp = (0:Lh-1) - Lfrac;              % 遅延0 = サンプル Lfrac
switch delay_unit
    case 'symbol', tau = samp/Fs*Rs; xlab='遅延 [symbol]';
    otherwise,     tau = samp/Fs*1e3; xlab='遅延 [ms]';
end
Pmax = max(abs(H(:)));
PdB = 20*log10(abs(H)/Pmax); PdB(PdB<-dyn) = -dyn;

% 表示する遅延範囲（エネルギーがある範囲に自動トリミング）
rowmax = max(PdB,[],2); keep=find(rowmax>-dyn);
if isempty(keep), keep=1:Lh; end
r1=max(1,keep(1)-round(0.05*Lh)); r2=min(Lh,keep(end)+round(0.05*Lh));

%% ==== 描画（Fig.14相当）====
figure('Name','時変インパルス応答 h(τ;t)','Position',[100 100 820 480]);
imagesc(tau(r1:r2), t, PdB(r1:r2,:).');   % x=遅延, y=時間, C=時間×遅延
set(gca,'YDir','normal'); colormap(jet); caxis([-dyn 0]);
cb=colorbar; ylabel(cb,'パワー [dB]（最大=0dB）');
xlabel(xlab); ylabel('時間 t [s]');
title(sprintf('時変インパルス応答 h(τ;t)  受信機ch=%d  （f_{wave}=%.2fHz, 波周期T=%.2fs）', ch_plot, f_wave, T_wave));

fprintf('遅延広がり: %.2f ms ｜ 表示時間: %.2f s（%.2f波周期）\n', Lmax/Fs*1e3, T_show, T_show/T_wave);
fprintf('※縦の直線＝静止パス（直達・海底反射）／時間方向に揺れる筋＝海面反射パス（時変）\n');

%% ================= ローカル関数 =================
function H = build_snapH(Arr_all,ch_rr,ch_rz,idx_sd,ch,n_snap,gmin,Fs,Lfrac,Lh)
    H=zeros(Lh,n_snap);
    for k=1:n_snap
        amp=Arr_all{k}(ch_rr(ch),ch_rz(ch),idx_sd).A; dl=real(Arr_all{k}(ch_rr(ch),ch_rz(ch),idx_sd).delay);
        v=(dl>0); amp=amp(v); dl=dl(v); dl=dl-gmin; v=(dl>=0); amp=amp(v); dl=dl(v);
        if isempty(dl), continue; end
        H(:,k)=build_cir_frac(amp,dl*Fs+Lfrac,Lh,Lfrac);
    end
end
function h = cir_at_phase(Hc, phi, n_snap)
    f=mod(phi,2*pi)/(2*pi)*n_snap; i0=floor(f); frac=f-i0;
    a=mod(i0,n_snap)+1; b=mod(i0+1,n_snap)+1; h=(1-frac)*Hc(:,a)+frac*Hc(:,b);
end
function h = build_cir_frac(amp, cs, Lh, L)
    h=zeros(Lh,1);
    for p=1:numel(amp)
        c=cs(p); m=(floor(c)-L:floor(c)+L).'; ok=m>=0 & m<=Lh-1; m=m(ok); if isempty(m), continue; end
        x=m-c; w=0.5*(1+cos(pi*x/(L+1))); h(m+1)=h(m+1)+amp(p)*(sinc(x).*w);
    end
end
