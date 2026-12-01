%% ============================================================
%  comm_quality_diagnostic.m
%  通信精度を【星座図 ＋ CIR ＋ MSE】の3点セットで観察する診断。
%  海面時変チャネル上で NLMS / IPNLMS / BL21IPNLMS を比較。
%
%  観察する3要素:
%   ① MSE学習曲線  : |d(n)-y(n)|^2 の推移（真のシンボル基準）。
%                    収束の速さ・時変への追従・判定帰還後の安定性が分かる（Kida2026 Fig.12相当）
%   ② CIR（推定）  : 収束後のFBフィルタ係数 |b| の遅延プロファイル。
%                    等化器が捉えた残響(チャネル尾部)の構造。BL21はブロックスパースに、
%                    NLMSは全体に広がる（Kida2026 Fig.7相当）
%   ③ 星座図       : 検定区間の最終出力
%
%  依存: read_arrivals_asc.m, rrc_time_domain.m
%  前提: JamTank_Arr_wave01..08.arr（run_wave_bellhop 済み）
% ============================================================
arr_base='JamTank_Arr'; n_snap=8;
f_wave=1.0; T_wave=1/f_wave;          % ★波周期
Rs=5000; Sps=16; Fs=Rs*Sps; numSymbols=2000; alpha=0.25;
Ncycle=max(20,ceil(4.5/alpha)); SNR_dB=20; Lfrac=16;
K_SUB_MAX=8; Nf=20; Nb=40; Kblk=10;
mu=0.2; gamma_reg=0.025; mu_pll=0.01; Ntrain=600; delta=1e-3;
Ntrials=8;                            % MSE平滑化のため数試行を平均
CHMODE='TV';                          % 'TV'=時変 / 'ST'=静的（観察対象チャネル）

ALGOS={'NLMS','IPNLMS','BL21IPNLMS'}; BETA=[-1 -0.2 0.2]; GAMA=[0 0 gamma_reg]; USEBLK=[false false true];
nA=numel(ALGOS); col=[0.2 0.3 0.8; 0.8 0.4 0.1; 0.1 0.6 0.2];

%% 読込・CIR構築
Arr_all=cell(n_snap,1);
for k=1:n_snap
    fk=sprintf('%s_wave%02d.arr',arr_base,k);
    if ~isfile(fk), error('見つかりません: %s',fk); end
    [Arr_all{k},~]=read_arrivals_asc(fk);
end
Nrr=size(Arr_all{1},1); Nrz=size(Arr_all{1},2); NUM_RX=Nrr*Nrz; idx_sd=1;
K_SUB=min(K_SUB_MAX,NUM_RX); ch_sub=min(K_SUB,ceil((1:NUM_RX)'/ceil(NUM_RX/K_SUB)))';
ch_rr=zeros(NUM_RX,1); ch_rz=zeros(NUM_RX,1); cc=0;
for irr=1:Nrr, for irz=1:Nrz, cc=cc+1; ch_rr(cc)=irr; ch_rz(cc)=irz; end, end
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
Hcir=cell(NUM_RX,1);
for ch=1:NUM_RX
    Hk=zeros(Lh,n_snap);
    for k=1:n_snap
        amp=Arr_all{k}(ch_rr(ch),ch_rz(ch),idx_sd).A; dl=real(Arr_all{k}(ch_rr(ch),ch_rz(ch),idx_sd).delay);
        v=(dl>0); amp=amp(v); dl=dl(v); dl=dl-gmin; v=(dl>=0); amp=amp(v); dl=dl(v);
        if isempty(dl), continue; end
        Hk(:,k)=build_cir_frac(amp,dl*Fs+Lfrac,Lh,Lfrac);
    end
    Hcir{ch}=Hk;
end
Lblk=max(Sps,round(Fs*T_wave/64));
rrc=rrc_time_domain(Rs,Ncycle,alpha,Fs); bad=~isfinite(rrc);
if any(bad), val=alpha/sqrt(2)*((1+2/pi)*sin(pi/(4*alpha))+(1-2/pi)*cos(pi/(4*alpha))); rrc(bad)=val; end
rrc=rrc(:)/sqrt(sum(abs(rrc).^2)); gd=Ncycle*Sps;

MSEacc=zeros(nA,numSymbols); Bfin=cell(nA,1); syms_show=cell(nA,1);
fprintf('診断: %sチャネル, %s, %d試行平均\n', CHMODE, strjoin(ALGOS,'/'), Ntrials);

for it=1:Ntrials
    bits=randi([0 1],2*numSymbols,1); symbols=(2*bits(1:2:end)-1)+1i*(2*bits(2:2:end)-1);
    up=zeros(numSymbols*Sps,1); up(1:Sps:end)=symbols; tx=conv(up,rrc); Ltx=length(tx);
    plen=Ltx+3*Lh+4*length(rrc); sub=zeros(plen,K_SUB); sub_ac=zeros(plen,K_SUB);
    for ch=1:NUM_RX
        Hk=Hcir{ch}; if all(Hk(:)==0), continue; end
        h_probe=Hk(:,1); g=conj(flipud(h_probe));
        if strcmp(CHMODE,'TV'), rx=tv_channel(tx,Hk,Fs,T_wave,Lblk,n_snap); else, rx=fftconv(tx,h_probe); end
        sp=mean(abs(rx).^2); np=sp/10^(SNR_dB/10);
        rx=rx+sqrt(np/2)*(randn(size(rx))+1i*randn(size(rx)));
        z=fftconv(fftconv(rx,rrc),g); hac=fftconv(h_probe,g);
        si=ch_sub(ch); Lz=min(length(z),plen); sub(1:Lz,si)=sub(1:Lz,si)+z(1:Lz);
        La=min(length(hac),plen); sub_ac(1:La,si)=sub_ac(1:La,si)+hac(1:La);
    end
    X=get_beams(sub,sub_ac,ch_sub,K_SUB,Sps,numSymbols,symbols,gd,Ntrain);
    ti=(Ntrain+1):numSymbols;
    for ai=1:nA
        if isempty(X), continue; end
        [y,bb]=mc_prop_dfe_log(X,symbols,Nf,Nb,Kblk,mu,mu,BETA(ai),GAMA(ai),USEBLK(ai),Ntrain,mu_pll,delta);
        MSEacc(ai,:)=MSEacc(ai,:)+(abs(symbols-y).^2).';   % 真のシンボル基準MSE
        if it==Ntrials, Bfin{ai}=bb; syms_show{ai}=y(ti); end
    end
end
MSE=MSEacc/Ntrials;

%% ==== 描画: ①MSE ②CIR(FB) ③星座図 ====
qpsk=[1+1i,1-1i,-1+1i,-1-1i]; tapms=(1:Nb)/Rs*1e3;
figure('Name','通信精度診断: 星座図+CIR+MSE','Position',[60 60 1150 820]);

% ① MSE学習曲線（上段フル幅）
subplot(3,nA,1:nA);
for ai=1:nA
    m=10*log10(movmean(MSE(ai,:),31)+eps);
    plot(1:numSymbols,m,'LineWidth',1.6,'Color',col(ai,:)); hold on;
end
yl=ylim; plot([Ntrain Ntrain],yl,'k--'); text(Ntrain,yl(2),' 訓練終了→判定帰還','VerticalAlignment','top');
grid on; xlabel('シンボル番号 n'); ylabel('MSE=|d-y|^2 [dB]');
title(sprintf('① MSE学習曲線（%sチャネル, %d試行平均, 31点平滑）',CHMODE,Ntrials));
legend(ALGOS,'Location','northeast');

% ② CIR（推定）= FB係数の遅延プロファイル
for ai=1:nA
    subplot(3,nA,nA+ai);
    if isempty(Bfin{ai}), continue; end
    stem(tapms,abs(Bfin{ai}),'filled','MarkerSize',3,'Color',col(ai,:)); grid on;
    xlabel('遅延 [ms]'); ylabel('|FB係数|');
    title(sprintf('② 推定CIR(FB) %s',ALGOS{ai}));
end

% ③ 星座図
for ai=1:nA
    subplot(3,nA,2*nA+ai);
    vv=syms_show{ai}; if isempty(vv)||~any(isfinite(vv)), vv=zeros(4,1); end
    plot(real(vv),imag(vv),'.','Color',col(ai,:),'MarkerSize',3); hold on;
    plot(real(qpsk),imag(qpsk),'r+','MarkerSize',11,'LineWidth',2); axis equal; grid on;
    L=max(3,ceil(max(abs([real(vv(:));imag(vv(:))]))+0.1)); if ~isfinite(L), L=3; end
    xlim([-L L]); ylim([-L L]);
    o=10*log10(sum(abs(vv).^2)/max(sum(abs(vv-round_qpsk(vv)).^2),eps)); %#ok<NASGU>
    title(sprintf('③ 星座図 %s',ALGOS{ai}));
end
sgtitle(sprintf('通信精度診断（%sチャネル, f_{wave}=%.2fHz, Nb=%d/K=%d, μ=%.2f γ=%.3f）',CHMODE,f_wave,Nb,Kblk,mu,gamma_reg),'FontWeight','bold');

fprintf('\n読み方:\n');
fprintf(' ①MSE: 下がって低く張り付く=良。訓練後(縦線)で跳ね上がる=判定帰還で破綻。\n');
fprintf(' ②CIR(FB): クラスタに集中=群スパース構造を捉えた(BL21期待)。全体に拡散=NLMS。\n');
fprintf(' ③星座図: 4点に集まる=良。\n');

%% ================= ローカル関数 =================
function [out,b] = mc_prop_dfe_log(X, symbols, Nf, Nb, Kblk, mu_a, mu_b, beta, gamma, useblk, Ntrain, mu_pll, delta)
% mc_prop_dfe と同一。最終FB係数 b も返す。
    [N,K]=size(X);
    A=zeros(Nf,K); for k=1:K, A(1,k)=1/K; end
    b=zeros(Nb,1); FF=zeros(Nf,K); theta=zeros(1,K); dhat=zeros(Nb,1); out=zeros(N,1);
    edges=round(linspace(0,Nb,Kblk+1));
    for n=1:N
        FF=[X(n,:); FF(1:end-1,:)]; Q=FF.*exp(-1i*theta);
        yv=sum(A.*Q,1); dtil=sum(yv)+b.'*dhat; out(n)=dtil;
        d=sign(real(dtil))+1i*sign(imag(dtil));
        if n<=Ntrain, dref=symbols(n); else, dref=d; end
        e=dref-dtil;
        for k=1:K
            a=A(:,k); q=Q(:,k);
            g=(1-beta)/(2*Nf)+(1+beta)*abs(a)/(2*sum(abs(a))+delta);
            Gqc=g.*conj(q); nrm=real(q'*(g.*q))+delta; upd=e*Gqc/nrm;
            if gamma>0, f=a/(norm(a)+delta); upd=upd-gamma*(g.*f - Gqc*(sum(q.*g.*f)/nrm)); end
            A(:,k)=a+mu_a*upd;
        end
        g=(1-beta)/(2*Nb)+(1+beta)*abs(b)/(2*sum(abs(b))+delta);
        Gdc=g.*conj(dhat); nrmb=real(dhat'*(g.*dhat))+delta; updb=e*Gdc/nrmb;
        if gamma>0 && useblk
            gsub=zeros(Nb,1);
            for kk=1:Kblk, ii=edges(kk)+1:edges(kk+1); if isempty(ii), continue; end
                gsub(ii)=b(ii)/(norm(b(ii))+delta); end
            updb=updb-gamma*(g.*gsub - Gdc*(sum(dhat.*g.*gsub)/nrmb));
        end
        b=b+mu_b*updb;
        theta=theta+mu_pll*imag(yv.*conj(dref)); dhat=[d; dhat(1:end-1)];
    end
end
function r=round_qpsk(v), r=sign(real(v))+1i*sign(imag(v)); end
function rx = tv_channel(tx, Hc, Fs, T_wave, Lblk, n_snap)
    Ltx=length(tx); Lh=size(Hc,1); rx=zeros(Ltx+Lh-1,1); nblk=ceil(Ltx/Lblk);
    for m=1:nblk
        a=(m-1)*Lblk+1; b=min(m*Lblk,Ltx); tc=((a+b)/2)/Fs;
        phi=2*pi*mod(tc,T_wave)/T_wave; h=cir_at_phase(Hc,phi,n_snap);
        c=fftconv(tx(a:b),h); rx(a:a+length(c)-1)=rx(a:a+length(c)-1)+c;
    end
end
function h = cir_at_phase(Hc, phi, n_snap)
    f=mod(phi,2*pi)/(2*pi)*n_snap; i0=floor(f); frac=f-i0;
    a=mod(i0,n_snap)+1; b=mod(i0+1,n_snap)+1; h=(1-frac)*Hc(:,a)+frac*Hc(:,b);
end
function X = get_beams(sub_ptr,sub_ac,ch_sub,K_SUB,Sps,numSymbols,symbols,gd,Ntrain)
    X=zeros(numSymbols,K_SUB); valid=false(K_SUB,1);
    for s=1:K_SUB
        if all(sub_ac(:,s)==0), continue; end
        [~,pk]=max(abs(sub_ac(:,s)));
        beam=find_sample(sub_ptr(:,s),pk,Sps,numSymbols,symbols,3*gd+4*Sps,Ntrain);
        if isempty(beam), continue; end
        tr=1:Ntrain; a=(symbols(tr)'*beam(tr))/(symbols(tr)'*symbols(tr));
        if abs(a)<eps||any(~isfinite(beam)), continue; end
        if mean(abs(symbols(tr)-beam(tr)/a).^2)<3, X(:,s)=beam/a; valid(s)=true; end
    end
    X=X(:,valid);
end
function h = build_cir_frac(amp, cs, Lh, L)
    h=zeros(Lh,1);
    for p=1:numel(amp)
        c=cs(p); m=(floor(c)-L:floor(c)+L).'; ok=m>=0 & m<=Lh-1; m=m(ok); if isempty(m), continue; end
        x=m-c; w=0.5*(1+cos(pi*x/(L+1))); h(m+1)=h(m+1)+amp(p)*(sinc(x).*w);
    end
end
function y = fftconv(a, b), n=length(a)+length(b)-1; y=ifft(fft(a(:),n).*fft(b(:),n)); end
function sym = find_sample(sig, start, Sps, numSymbols, symbols, maxoff, Ntr)
    bestd=0; best=-inf;
    for d=0:Sps:maxoff
        o=start+d; idx=o+(0:numSymbols-1)*Sps; if idx(1)<1||idx(end)>length(sig), continue; end
        cand=sig(idx); v=osnr_of(cand(1:Ntr),symbols(1:Ntr)); if v>best, best=v; bestd=d; end
    end
    sym=[]; best=-inf;
    for d=bestd-Sps:bestd+Sps
        o=start+d; idx=o+(0:numSymbols-1)*Sps; if idx(1)<1||idx(end)>length(sig), continue; end
        cand=sig(idx); v=osnr_of(cand(1:Ntr),symbols(1:Ntr)); if v>best, best=v; sym=cand; end
    end
end
function v = osnr_of(cand, symbols)
    g0=(symbols'*cand)/(symbols'*symbols); if abs(g0)<eps, v=-inf; return; end
    cc=cand/g0; v=sum(abs(symbols).^2)/max(sum(abs(symbols-cc).^2),eps);
end
