%% ============================================================
%  SCM_LMS_DFE_simulator_ver1.m
%  サブアレイPTR → SCM-MRC合成 → 単一LMS(NLMS)-DFE。
%  ★OSNRを Kida2017 の【式5】に忠実化した版（内積スケーリングを排除）。
%
%  Kida et al., Jpn. J. Appl. Phys. 56, 07JG04 (2017) 式(5):
%     OSNR = 10·log10( Σ_k |d(k)|^2 / Σ_k |d(k) - d_hat(k)|^2 )
%     d(k)     = 送信シンボル（真値）
%     d_hat(k) = DFE出力そのもの（＝等化器の軟判定出力 y, 再スケーリングなし）
%
%  これまでの eval_region は d_hat = y/g0（g0=(s'y)/(s's)：内積スケーリング）と
%  していた。これは式5に無い追加処理で、低SNRで数dBの差（biased/unbiased SNRの差）
%  を生む。本版では d_hat = y をそのまま用い、式5に厳密準拠する。
%
%  faithfulness（論文のTrainingフレーム Fig.5 に沿う）:
%   ・ビーム同相化ゲイン / MRC重み / タイミング微調整は【トレーニング区間のみ】で推定。
%     検定区間の真値は OSNR/BER 評価にしか使わない（受信処理にはgenieを使わない）。
%
%  参考値として、従来の g0 あり OSNR と |g0| も併記（差の確認用）。
%  依存: read_arrivals_asc.m, rrc_time_domain.m
% ============================================================
arr_file = 'JamTank_Arr_ver3.arr';    % ★使用中のARRに合わせる
[Arr, Pos] = read_arrivals_asc(arr_file);
Nrr=size(Arr,1); Nrz=size(Arr,2); Nsd=size(Arr,3); NUM_RX=Nrr*Nrz;
fprintf('ARR: 距離%d × 深度%d = %dch, 音源%d\n', Nrr,Nrz,NUM_RX,Nsd);

%% ==== 信号パラメータ ====
Rs=5000; Sps=16; Fs=Rs*Sps; numSymbols=2000;
alpha  = 0.25;
Ncycle = 20; Ncycle = max(Ncycle, ceil(4.5/alpha));
SNR_dB = 20;
Lfrac  = 16;

%% ==== サブアレイ・LMS-DFE ====
K_SUB = min(8, NUM_RX);
ch_sub = min(K_SUB, ceil((1:NUM_RX)'/ceil(NUM_RX/K_SUB)))';
Nf=20; Nb=15; mu_lms=0.3; mu_pll=0.01; Ntrain=600;
Ntrials = 10;

fprintf('【SCM+単一LMS-DFE / 式5準拠】α=%.2f Lfrac=%d | K=%d Nf=%d Nb=%d μ_lms=%.2f | Rs=%d %d試行\n\n', ...
        alpha,Lfrac,K_SUB,Nf,Nb,mu_lms,Rs,Ntrials);

ch_rr=zeros(NUM_RX,1); ch_rz=zeros(NUM_RX,1); cc=0;
for irr=1:Nrr, for irz=1:Nrz, cc=cc+1; ch_rr(cc)=irr; ch_rz(cc)=irz; end, end

%% ==== RRC（送受共用）====
rrc = rrc_time_domain(Rs, Ncycle, alpha, Fs);
bad=~isfinite(rrc);
if any(bad)
    val=alpha/sqrt(2)*((1+2/pi)*sin(pi/(4*alpha))+(1-2/pi)*cos(pi/(4*alpha)));
    rrc(bad)=val; fprintf('  （RRC特異点 %d 点を補修）\n',nnz(bad));
end
rrc=rrc(:)/sqrt(sum(abs(rrc).^2)); gd=Ncycle*Sps;

% 式5(忠実)の信号/誤差電力、参考(g0あり)のOSNR、|g0|を格納
P_sig=zeros(Nsd,Ntrials); P_err=zeros(Nsd,Ntrials);   % 式5: Σ|s|^2, Σ|s-y|^2
O_ref=nan(Nsd,Ntrials);                               % 参考: g0ありOSNR
G0mag=nan(Nsd,Ntrials);                               % |g0|（1からのズレ診断）
BERv =zeros(Nsd,Ntrials);
syms_show=cell(Nsd,1);

for idx_sd=1:Nsd
    gmin=inf; Lmax=0;
    for ch=1:NUM_RX
        d=real(Arr(ch_rr(ch),ch_rz(ch),idx_sd).delay); d=d(d>0);
        if ~isempty(d), gmin=min(gmin,min(d)); end
    end
    for ch=1:NUM_RX
        d=real(Arr(ch_rr(ch),ch_rz(ch),idx_sd).delay); d=d(d>0)-gmin; d=d(d>=0);
        if ~isempty(d), Lmax=max(Lmax, round(max(d)*Fs)+1); end
    end
    Lh = Lmax + 2*Lfrac + 4;

    for it=1:Ntrials
        %% 送信 QPSK → RRC
        bits=randi([0 1],2*numSymbols,1);
        symbols=(2*bits(1:2:end)-1)+1i*(2*bits(2:2:end)-1);
        up=zeros(numSymbols*Sps,1); up(1:Sps:end)=symbols;
        tx=conv(up,rrc); Ltx=length(tx);

        ptr_buf_len=Ltx+3*Lh+4*length(rrc);
        sub_ptr=zeros(ptr_buf_len,K_SUB); sub_ac=zeros(ptr_buf_len,K_SUB);

        for ch=1:NUM_RX
            amp=Arr(ch_rr(ch),ch_rz(ch),idx_sd).A; dl=real(Arr(ch_rr(ch),ch_rz(ch),idx_sd).delay);
            v=(dl>0); amp=amp(v); dl=dl(v); dl=dl-gmin; v=(dl>=0); amp=amp(v); dl=dl(v);
            if isempty(dl), continue; end
            cs = dl*Fs + Lfrac;
            h  = build_cir_frac(amp, cs, Lh, Lfrac);
            rxBase=fftconv(tx,h);
            sp=mean(abs(rxBase).^2); np=sp/10^(SNR_dB/10);
            rxn=rxBase+sqrt(np/2)*(randn(size(rxBase))+1i*randn(size(rxBase)));
            rxmf=fftconv(rxn,rrc);
            g=conj(flipud(h));
            z=fftconv(rxmf,g); hac=fftconv(h,g);
            Lz=min(length(z),ptr_buf_len); La=min(length(hac),ptr_buf_len);
            si=ch_sub(ch);
            sub_ptr(1:Lz,si)=sub_ptr(1:Lz,si)+z(1:Lz);
            sub_ac(1:La,si) =sub_ac(1:La,si)+hac(1:La);
        end

        %% ビーム抽出：タイミング微調整・同相化ゲインは【トレーニング区間のみ】で推定
        X=zeros(numSymbols,K_SUB); valid=false(K_SUB,1); err_beam=zeros(K_SUB,1);
        for s=1:K_SUB
            if all(sub_ac(:,s)==0), continue; end
            [~,pk]=max(abs(sub_ac(:,s)));
            beam=find_sample(sub_ptr(:,s),pk,Sps,numSymbols,symbols,3*gd+4*Sps,Ntrain);
            if isempty(beam), continue; end
            tr=1:Ntrain;                                   % ★推定はトレーニング区間のみ
            a=(symbols(tr)'*beam(tr))/(symbols(tr)'*symbols(tr));
            if abs(a)<eps||any(~isfinite(beam)), continue; end
            eb=mean(abs(symbols(tr)-beam(tr)/a).^2);
            if eb < 3
                X(:,s)=beam/a; valid(s)=true; err_beam(s)=eb;
            end
        end
        X=X(:,valid); err_beam=err_beam(valid); Kv=size(X,2);
        if Kv==0
            % 有効ビーム無し → 失敗として記録（式5: Pe を大きく）
            P_sig(idx_sd,it)=1; P_err(idx_sd,it)=1e3; BERv(idx_sd,it)=0.5;
            continue;
        end
        ti=(Ntrain+1):numSymbols;

        %% SCM-MRC（重みはトレーニング残差の逆数）→ 単一LMS-DFE
        scm=zeros(numSymbols,1); wsum=0;
        for k=1:Kv, wk=1/err_beam(k); scm=scm+wk*X(:,k); wsum=wsum+wk; end
        scm=scm/wsum;
        y=lms_dfe(scm,symbols,Nf,Nb,mu_lms,Ntrain);

        %% ★式5に忠実な OSNR（d_hat = y そのまま, g0なし）＋参考値
        if all(isfinite(y))
            [ps,pe,ber,g0,comp]=eval_eq5(symbols,y,ti);
            P_sig(idx_sd,it)=ps; P_err(idx_sd,it)=pe; BERv(idx_sd,it)=ber;
            G0mag(idx_sd,it)=abs(g0);
            O_ref(idx_sd,it)=10*log10(ps/sum(abs(symbols(ti)-y(ti)/g0).^2)); % 参考:g0あり
            syms_show{idx_sd}=comp;
        else
            P_sig(idx_sd,it)=1; P_err(idx_sd,it)=1; BERv(idx_sd,it)=0.5;
        end
    end
end

%% ==== 集計・出力 ====
disp('==========================================================================');
fprintf(' SCM+単一LMS-DFE【式5準拠 OSNR】（%d試行, Rs=%d, α=%.2f, SNR=%ddB, μ=%.2f）\n', ...
        Ntrials,Rs,alpha,SNR_dB,mu_lms);
disp('==========================================================================');
fprintf(' 式5: OSNR = Σ|d|^2 / Σ|d - y|^2 （y=DFE出力そのまま, 内積スケーリングなし）\n');
for idx_sd=1:Nsd
    % 式5(忠実): 線形平均・中央値・失敗率
    o5_lin = 10*log10(mean(P_sig(idx_sd,:))/mean(P_err(idx_sd,:)));
    o5_tr  = 10*log10(P_sig(idx_sd,:)./P_err(idx_sd,:));
    o5_med = median(o5_tr,'omitnan');
    fr     = mean(o5_tr<10|isnan(o5_tr))*100;
    oref   = median(O_ref(idx_sd,:),'omitnan');
    g0m    = median(G0mag(idx_sd,:),'omitnan');
    fprintf('【音源%d】\n',idx_sd);
    fprintf('  ★式5準拠 OSNR : 線形平均 %6.2f / 中央値 %6.2f dB   失敗率 %3.0f%%   BER %.4f\n', ...
            o5_lin, o5_med, fr, mean(BERv(idx_sd,:)));
    fprintf('    (参考) g0あり OSNR 中央値 %6.2f dB   |g0|中央値 %.3f（1に近いほど差は小）\n', ...
            oref, g0m);
    fprintf('    → 式5との差 %+.2f dB（低SNRほど開く。|g0|が1なら差はほぼ無い）\n\n', oref-o5_med);
end

%% ==== 星座図（式5で評価した y をそのまま表示）====
qpsk=[1+1i,1-1i,-1+1i,-1-1i];
figure('Name','SCM+LMS-DFE（式5準拠）','Position',[100 100 340*Nsd 360]);
for idx_sd=1:Nsd
    o5_lin = 10*log10(mean(P_sig(idx_sd,:))/mean(P_err(idx_sd,:)));
    vv=syms_show{idx_sd}; if isempty(vv)||~any(isfinite(vv)), vv=zeros(4,1); end
    subplot(1,Nsd,idx_sd);
    plot(real(vv),imag(vv),'.','Color',[0.1 0.6 0.9],'MarkerSize',3); hold on;
    plot(real(qpsk),imag(qpsk),'r+','MarkerSize',12,'LineWidth',2); axis equal; grid on;
    lim=safelim(vv); xlim([-lim lim]); ylim([-lim lim]);
    title(sprintf('音源%d  OSNR(式5)=%.1fdB',idx_sd,o5_lin));
end
sgtitle(sprintf('SCM+単一LMS-DFE / 式5準拠（α=%.2f, K=%d, Nf=%d, Nb=%d, μ=%.2f）',alpha,K_SUB,Nf,Nb,mu_lms),'FontWeight','bold');

%% ================= ローカル関数 =================
function [psig, perr, ber, g0, comp] = eval_eq5(symbols, y, idx)
% Kida2017 式(5) に忠実: d_hat = y そのまま（再スケーリングなし）
    s=symbols(idx); yy=y(idx);
    psig=sum(abs(s).^2);
    perr=sum(abs(s-yy).^2);                 % ★ s - y をそのまま（g0で割らない）
    ber =mean([real(yy)>0,imag(yy)>0]~=[real(s)>0,imag(s)>0],'all');
    g0  =(s'*yy)/(s'*s);                    % 参考: 内積スケーリング係数（1からのズレ診断）
    comp=yy;                                % 星座図も y そのまま
end

function L = safelim(v)
    a = abs([real(v(:)); imag(v(:))]); a = a(isfinite(a));
    if isempty(a), L = 3; else, L = max(3, ceil(max(a))); end
end

function h = build_cir_frac(amp, cs, Lh, L)
    h=zeros(Lh,1);
    for p=1:numel(amp)
        c=cs(p); m=(floor(c)-L:floor(c)+L).';
        ok=m>=0 & m<=Lh-1; m=m(ok); if isempty(m), continue; end
        x=m-c; w=0.5*(1+cos(pi*x/(L+1)));
        h(m+1)=h(m+1)+amp(p)*(sinc(x).*w);
    end
end

function y = fftconv(a, b)
    n=length(a)+length(b)-1; y=ifft(fft(a(:),n).*fft(b(:),n));
end

function sym = find_sample(sig, start, Sps, numSymbols, symbols, maxoff, Ntr)
% タイミング微調整は【トレーニング区間 1:Ntr のみ】でスコアリング（genie排除）
    bestd=0; best=-inf;
    for d=0:Sps:maxoff
        o=start+d; idx=o+(0:numSymbols-1)*Sps;
        if idx(1)<1||idx(end)>length(sig), continue; end
        cand=sig(idx); v=osnr_of(cand(1:Ntr),symbols(1:Ntr));
        if v>best, best=v; bestd=d; end
    end
    sym=[]; best=-inf;
    for d=bestd-Sps:bestd+Sps
        o=start+d; idx=o+(0:numSymbols-1)*Sps;
        if idx(1)<1||idx(end)>length(sig), continue; end
        cand=sig(idx); v=osnr_of(cand(1:Ntr),symbols(1:Ntr));
        if v>best, best=v; sym=cand; end
    end
end

function v = osnr_of(cand, symbols)
% 焦点探索の採点用（タイミング選択のみ。最終OSNRには使わない）
    g0=(symbols'*cand)/(symbols'*symbols);
    if abs(g0)<eps, v=-inf; return; end
    cc=cand/g0; v=sum(abs(symbols).^2)/max(sum(abs(symbols-cc).^2),eps);
end

function out = lms_dfe(x, symbols, Nf, Nb, mu, Ntrain)
% 単一チャネル LMS-DFE（正規化LMS/NLMS, 0<μ<2）
    N=length(x); Ntap=Nf+Nb; w=zeros(Ntap,1); w(1)=1;
    ff=zeros(Nf,1); fb=zeros(Nb,1); out=zeros(N,1);
    for n=1:N
        ff=[x(n); ff(1:end-1)]; u=[ff; -fb]; y=w'*u; out(n)=y;
        d=sign(real(y))+1i*sign(imag(y));
        if n<=Ntrain, s_ref=symbols(n); fb_new=symbols(n); else, s_ref=d; fb_new=d; end
        e=s_ref-y;
        w=w + (mu/(eps+real(u'*u)))*conj(e)*u;     % NLMS更新
        fb=[fb_new; fb(1:end-1)];
    end
end
