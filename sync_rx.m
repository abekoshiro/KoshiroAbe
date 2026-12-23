%% ============================================================
%  sync_rx.m  【同期の確立（チャープ相関）— 検証専用】
%  実験受信 cut_data を、既知チャープとの整合フィルタで同期する。
%   ・既知チャープ(probe)を録音fsにリサンプル → 受信と相関 → ピーク=チャープ到来
%   ・ピークは鋭いか（＝ちゃんと同期できるか）を確認
%   ・チャープが1回か複数回かも検出（findpeaks）
%   ・チャープ+250ms のデータ先頭を推定し、波形・スペクトログラムで確認
%   ・最後に「データ先頭からDDC→数百シンボル」で素の星座図を見て、データが居るか確認
%
%  まず「同期が立つ」ことだけを確実にする。復調・等化は別スクリプト。
%  入力: cut_data.mat（cut_data[samp×26], fs=500k）, sig_simple_seed00.mat（probe等）
%  依存: rrc_time_domain.m, Signal Processing Toolbox(resample,hilbert,findpeaks)
% ============================================================
rx_file='cut_data.mat'; gt_file='sig_simple_seed00.mat';
guard_after = 0.25;        % ★チャープ後→データまで [s]（250ms）
fs_tx=200e3; Alpha=0.25; Ncycle=30;

%% 読込
Rr=load(rx_file); G=load(gt_file);
rx=Rr.cut_data; fs=double(Rr.fs);
if size(rx,2)<size(rx,1), rxpb=double(rx(:,2:end)); else, rxpb=double(rx(2:end,:)).'; end
M=size(rxpb,2); Np=size(rxpb,1);
probe=double(G.probe(:));          % 200kHzの既知チャープ(passband)
Fc=double(G.Fc); BW=double(G.BW); symbol=G.symbol(:); s_train=G.s_train(:);
fprintf('受信 %dsamp × %dch, fs=%.0f Hz（%.2f s）\n', Np, M, fs, Np/fs);

%% ① チャープを録音fsにリサンプル
replica = resample(probe, round(fs), 200000);    % 200k→500k（×5/2）
Lr=length(replica);
fprintf('チャープ: %dサンプル(@200k) → %dサンプル(@%.0f, %.1fms)\n', numel(probe), Lr, fs, Lr/fs*1e3);

%% ② 最強chで整合フィルタ → 相関
pw=sum(abs(rxpb).^2,1); [~,ic]=max(pw);
ch=rxpb(:,ic);
Lc=Np+Lr-1; Lp=2^nextpow2(Lc);
xc=ifft(fft(ch,Lp).*fft(flipud(replica),Lp)); xc=real(xc(1:Lc));
env=abs(hilbert(xc)); env=env/max(env);

% 複数チャープ検出
[pkvals,pklocs]=findpeaks(env,'MinPeakHeight',0.5,'MinPeakDistance',round(0.1*fs));
fprintf('チャープ相関ピーク: %d個検出（0.5以上）\n', numel(pklocs));
[~,im]=max(pkvals); pk=pklocs(im);              % 最大ピーク
chirp_start = pk - Lr + 1;                       % 整合ピークはチャープ末尾 → 先頭を逆算
data_start  = chirp_start + round(guard_after*fs);
fprintf('最大ピーク: サンプル%d | チャープ先頭≈%d(%.4fs) | データ先頭≈%d(%.4fs)\n',...
        pk, chirp_start, chirp_start/fs, data_start, data_start/fs);

%% ③ データが本当にそこにあるか：DDC→数百シンボルで素の星座図
Ncheck=1000;                                     % 確認シンボル数
SPS=round(fs_tx/BW);
% データ先頭から必要サンプルを切り出し → 200kへ
need = round((Ncheck+50)*SPS * fs/fs_tx);        % 録音fsでの必要長
seg = ch(max(1,data_start):min(Np, data_start+need));
seg2 = resample(seg, 200000, round(fs));         % 500k→200k
t2=(0:numel(seg2)-1).'/fs_tx;
rrc=rrc_time_domain(BW,Ncycle,Alpha,fs_tx);
bad=~isfinite(rrc); if any(bad), rrc(bad)=Alpha/sqrt(2)*((1+2/pi)*sin(pi/(4*Alpha))+(1-2/pi)*cos(pi/(4*Alpha))); end
rrc=rrc(:)/sqrt(sum(abs(rrc).^2)); gd=Ncycle*SPS;
bb = conv(seg2.*exp(-1i*2*pi*Fc*t2), rrc);       % DDC+RRC
% training相関で最初のシンボル位置を微調整
best=-inf; off=gd+1;
for o=1:2*SPS+gd
    idx=o+(0:numel(s_train)-1)*SPS; if idx(end)>numel(bb), break; end
    r=bb(idx); a=(s_train'*r)/(s_train'*s_train); if abs(a)<eps, continue; end
    v=sum(abs(s_train).^2)/max(sum(abs(s_train-r/a).^2),eps); if v>best, best=v; off=o; end
end
idx=off+(0:Ncheck-1)*SPS; idx=idx(idx<=numel(bb));
rsym=bb(idx); stx=symbol(1:numel(idx));
a=(stx(1:numel(s_train))'*rsym(1:numel(s_train)))/(s_train'*s_train); rsym=rsym/a;
fprintf('データ確認: training整合OSNR %.1f dB（高いほど同期良好）\n', 10*log10(best));

%% ==== 図 ====
figure('Name','同期確立（チャープ相関）','Position',[60 60 1150 760]);
tt=(0:Np-1)/fs;
% 波形全体＋チャープ/データ位置
subplot(3,2,1); plot(tt, ch); grid on; hold on;
yl=ylim; plot([chirp_start chirp_start]/fs,yl,'r--'); plot([data_start data_start]/fs,yl,'g--');
xlabel('時間[s]'); ylabel('振幅'); title(sprintf('受信ch%d 波形（赤=チャープ先頭, 緑=データ先頭）',ic));
% 相関（全体）
subplot(3,2,2); plot((0:Lc-1)/fs, env); grid on; hold on;
plot(pklocs/fs, pkvals,'rv'); xlabel('時間[s]'); ylabel('|相関|(正規化)');
title(sprintf('チャープ整合フィルタ（%d個ピーク）',numel(pklocs)));
% 相関ピーク拡大＝実CIR
subplot(3,2,3);
w0=max(1,pk-round(1e-3*fs)); w1=min(Lc,pk+round(10e-3*fs));
plot(((w0:w1)-pk)/fs*1e3, env(w0:w1)); grid on;
xlabel('遅延[ms]（ピーク=0）'); ylabel('|相関|'); title('ピーク周辺＝実チャネル(CIR)・遅延広がり');
% スペクトログラム
subplot(3,2,4);
win=2048; hop=round(win/2); nseg=min(floor((Np-win)/hop),1200); Sxx=zeros(win/2,nseg); wv=hann(win);
for k=1:nseg, sgm=ch((k-1)*hop+(1:win)).*wv; F=fft(sgm); Sxx(:,k)=abs(F(1:win/2)); end
imagesc(((0:nseg-1)*hop+win/2)/fs,(0:win/2-1)*fs/win/1e3,20*log10(Sxx+eps));
set(gca,'YDir','normal'); ylim([0 30]); xlabel('時間[s]'); ylabel('kHz'); title('スペクトログラム（チャープ掃引→データ帯）');
% データ先頭の波形
subplot(3,2,5);
ws=data_start; we=min(Np, data_start+round(0.05*fs));
plot((ws:we)/fs, ch(ws:we)); grid on; xlabel('時間[s]'); ylabel('振幅'); title('データ先頭付近の波形（信号が始まるはず）');
% 素の星座図
subplot(3,2,6);
plot(real(rsym),imag(rsym),'.','MarkerSize',4); hold on; grid on; axis equal;
plot([1 -1 1 -1]/sqrt(2),[1 1 -1 -1]/sqrt(2),'r+','MarkerSize',12,'LineWidth',2);
title(sprintf('データ先頭%dシンボルの素の星座図\n（4点の塊が見えれば同期OK）',Ncheck)); L=3; xlim([-L L]); ylim([-L L]);
sgtitle('同期確立：相関ピークが鋭く・データ先頭に信号・星座図に4点塊 → 同期成功','FontWeight','bold');

fprintf('\n判定:\n');
fprintf(' ・相関ピーク(図右上)が1本鋭く立つか（複数なら各スロット前のチャープ）\n');
fprintf(' ・データ先頭(緑線/図左下)から信号バーストが始まるか → 250msで合っているか\n');
fprintf(' ・素の星座図(図右下)に4点の塊が見えるか → 見えれば同期OK, 次は等化\n');
fprintf(' ・もし250msでデータが始まらなければ guard_after を調整（チャープ先頭/末尾基準の違い等）\n');
