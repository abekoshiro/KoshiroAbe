%% ============================================================
%  equalizability_bound.m
%  「このチャネル＋受信機数で、そもそも等化可能か」の天井を測る診断。
%  適応(μ・訓練長・収束)を排除し、チャネル既知の【オフライン閉形式MMSE等化】で
%  到達可能なOSNRを算出。さらに【シンボルレートRsを変えたときの天井】も比較。
%
%  意図:
%   ・天井が高い（例>15dB）のに適応DFEが負dB → 問題は【適応】（RLS/μ/訓練長で改善可）
%   ・天井も低い → 問題は【チャネル/受信機数/Rs】（3Dで受信機増 or Rs低下が必要）
%   ・Rsを下げて天井が上がる → ISIが長すぎるのが主因（3Dより先にRs低下が効く）
%
%  静的チャネル（snapshot1）で評価。依存: read_arrivals_asc.m, rrc_time_domain.m
% ============================================================
arr_base='HandaiTank01'; n_snap=1;   % 静的なので1枚目だけ使う（_wave01）
Sps=16; alpha=0.5; Lfrac=16; numSymbols=3000; SNR_dB=20; Ntrials=3;
P=20; Nb=40;                          % FF半長(±P), FB長（天井評価用, 長め）
reg=1e-3;                             % MMSE正則化（数値安定）
Rs_list=[5000 2500 1000 500];         % ★Rsを振って天井の変化を見る

%% 1枚目ARR読込（静的）
f1=sprintf('%s_wave01.arr',arr_base);
if ~isfile(f1), f1=sprintf('%s.arr',arr_base); end
[Arr,~]=read_arrivals_asc(f1);
Nrr=size(Arr,1); Nrz=size(Arr,2); NUM_RX=Nrr*Nrz; idx_sd=1;
ch_rr=zeros(NUM_RX,1); ch_rz=zeros(NUM_RX,1); cc=0;
for irr=1:Nrr, for irz=1:Nrz, cc=cc+1; ch_rr(cc)=irr; ch_rz(cc)=irz; end, end
fprintf('=== 等化可能性の天井診断（静的, M=%d受信機, %d試行平均）===\n',NUM_RX,Ntrials);
fprintf('オフライン閉形式MMSE（チャネル既知相当）で到達可能OSNRを測定\n\n');

% 遅延（共通最小を引く）
gmin=inf;
for ch=1:NUM_RX
    d=real(Arr(ch_rr(ch),ch_rz(ch),idx_sd).delay); d=d(d>0);
    if ~isempty(d), gmin=min(gmin,min(d)); end
end

fprintf('%6s | %10s | %12s | %12s\n','Rs','素の平均OSNR','MMSE-LE','MMSE-DFE(天井)');
fprintf('%6s-+-%10s-+-%12s-+-%12s\n','------','----------','------------','------------');

for Rs=Rs_list
    Fs=Rs*Sps; Ncycle=max(20,ceil(4.5/alpha));
    rrc=rrc_time_domain(Rs,Ncycle,alpha,Fs); bad=~isfinite(rrc);
    if any(bad), val=alpha/sqrt(2)*((1+2/pi)*sin(pi/(4*alpha))+(1-2/pi)*cos(pi/(4*alpha))); rrc(bad)=val; end
    rrc=rrc(:)/sqrt(sum(abs(rrc).^2)); gd=Ncycle*Sps;
    % CIR長
    Lmax=0;
    for ch=1:NUM_RX
        d=real(Arr(ch_rr(ch),ch_rz(ch),idx_sd).delay); d=d(d>0)-gmin; d=d(d>=0);
        if ~isempty(d), Lmax=max(Lmax,round(max(d)*Fs)+1); end
    end
    Lh=Lmax+2*Lfrac+4;
    H=cell(NUM_RX,1);
    for ch=1:NUM_RX
        amp=Arr(ch_rr(ch),ch_rz(ch),idx_sd).A; dl=real(Arr(ch_rr(ch),ch_rz(ch),idx_sd).delay);
        v=(dl>0); amp=amp(v); dl=dl(v); dl=dl-gmin; v=(dl>=0); amp=amp(v); dl=dl(v);
        if isempty(dl), H{ch}=[]; continue; end
        H{ch}=build_cir_frac(amp,dl*Fs+Lfrac,Lh,Lfrac);
    end

    oRaw=[]; oLE=[]; oDFE=[];
    for it=1:Ntrials
        bits=randi([0 1],2*numSymbols,1); symbols=(2*bits(1:2:end)-1)+1i*(2*bits(2:2:end)-1);
        up=zeros(numSymbols*Sps,1); up(1:Sps:end)=symbols; tx=conv(up,rrc);
        % 各受信機を同期サンプル
        R=zeros(numSymbols,NUM_RX); vmask=false(NUM_RX,1); rawv=[];
        for ch=1:NUM_RX
            if isempty(H{ch}), continue; end
            rx=fftconv(tx,H{ch}); sp=mean(abs(rx).^2); np=sp/10^(SNR_dB/10);
            rx=rx+sqrt(np/2)*(randn(size(rx))+1i*randn(size(rx)));
            rxmf=fftconv(rx,rrc);
            [~,pk]=max(abs(rxmf)); start=max(1,pk-round(2.5*gd)); moff=5*gd+Lmax+4*Sps;
            r=find_sample(rxmf,start,Sps,numSymbols,symbols,moff,numSymbols);
            if isempty(r), continue; end
            a=(symbols'*r)/(symbols'*symbols); if abs(a)<eps, continue; end
            R(:,ch)=r/a; vmask(ch)=true; rawv(end+1)=osnr_db(symbols,r/a); %#ok<SAGROW>
        end
        R=R(:,vmask); M=size(R,2); if M==0, continue; end
        oRaw(end+1)=mean(rawv); %#ok<SAGROW>

        % 特徴量行列（中心FF ±P ＋ FB=真の過去シンボル）
        nn=(P+1):(numSymbols-P);
        FFfeat=zeros(numel(nn),(2*P+1)*M);
        c=0;
        for i=1:M, for j=-P:P, c=c+1; FFfeat(:,c)=R(nn+j,i); end, end
        FBfeat=zeros(numel(nn),Nb);
        for j=1:Nb, FBfeat(:,j)=symbols(nn-j); end
        s_t=symbols(nn);
        tr=1:round(numel(nn)/2); te=(round(numel(nn)/2)+1):numel(nn);

        % MMSE-LE（FFのみ）
        oLE(end+1)=mmse_fit_eval(FFfeat,s_t,tr,te,reg); %#ok<SAGROW>
        % MMSE-DFE（FF＋真シンボルFB＝天井）
        oDFE(end+1)=mmse_fit_eval([FFfeat FBfeat],s_t,tr,te,reg); %#ok<SAGROW>
    end
    fprintf('%6d | %10.2f | %12.2f | %12.2f\n', Rs, mean(oRaw), mean(oLE), mean(oDFE));
end

fprintf('\n読み方:\n');
fprintf(' ・MMSE-DFE(天井)が高いのに適応DFEが負dB → 問題は【適応】。RLS化/μ低下/訓練増で改善可。\n');
fprintf(' ・天井も低い → 【チャネル/受信機数】が限界。3Dで受信機を増やす価値あり。\n');
fprintf(' ・Rsを下げると天井が上がる → ISIが長すぎるのが主因。3Dより先にRs低下(or OFDM)が効く。\n');

%% ================= ローカル関数 =================
function o = mmse_fit_eval(Phi,s,tr,te,reg)
% 閉形式MMSE: 訓練(tr)で重み推定 → 検定(te)でOSNR
    Ptr=Phi(tr,:); str=s(tr);
    G=Ptr'*Ptr; G=G+reg*trace(G)/size(G,1)*eye(size(G));
    w=G\(Ptr'*str);
    yhat=Phi(te,:)*w;
    o=osnr_db(s(te),yhat);
end
function o = osnr_db(s,y)
    o=10*log10(sum(abs(s).^2)/max(sum(abs(s-y).^2),eps));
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
        cand=sig(idx); v=osnr_lin(cand(1:Ntr),symbols(1:Ntr)); if v>best, best=v; bestd=d; end
    end
    sym=[]; best=-inf;
    for d=bestd-Sps:bestd+Sps
        o=start+d; idx=o+(0:numSymbols-1)*Sps; if idx(1)<1||idx(end)>length(sig), continue; end
        cand=sig(idx); v=osnr_lin(cand(1:Ntr),symbols(1:Ntr)); if v>best, best=v; sym=cand; end
    end
end
function v = osnr_lin(cand, symbols)
    g0=(symbols'*cand)/(symbols'*symbols); if abs(g0)<eps, v=-inf; return; end
    cc=cand/g0; v=sum(abs(symbols).^2)/max(sum(abs(symbols-cc).^2),eps);
end
