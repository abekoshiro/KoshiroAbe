%% ============================================================
%  demod_rx_stage1.m  【受信復調 — フロントエンド検証版】
%  実験の cut_data（25受波器, 500kHz, パスバンド）を復調する前段：
%    リサンプル → DDC → 同期 → シンボルサンプリング → 同相合成 → 星座図
%  まずここが正しく動く（QPSKの4点が見える）ことを確認してから等化器を足す。
%
%  入力:
%   ・受信: cut_data.mat （cut_data [samples×26], fs）  ※ch1はクロック→無視
%   ・正解: sig_simple_seed00.mat （symbol, s_train, s_data, Fc, BW, probe）
%  依存: rrc_time_domain.m, Signal Processing Toolbox(resample)
% ============================================================
rx_file  = 'cut_data.mat';            % ★受信ファイル名
gt_file  = 'sig_simple_seed00.mat';   % 正解（送信）
Alpha    = 0.25;                      % ロールオフ（送信生成時と同じ）
Ncycle   = 30;                        % RRCスパン（modulate_signal_time_domain と同じ）
fs_tx    = 200e3;                     % 送信サンプリング（リサンプル先）

%% ==== 読込 ====
R=load(rx_file);  G=load(gt_file);
rx_all = R.cut_data;  fs_rec = double(R.fs);
if size(rx_all,2) < size(rx_all,1)      % [samples×ch] を想定（26列）
    rxpb = double(rx_all(:,2:end));     % ch1(クロック)を捨て、ch2..26
else
    rxpb = double(rx_all(2:end,:)).';
end
M = size(rxpb,2);
Fc = double(G.Fc); BW = double(G.BW);
symbol = G.symbol(:); s_train = G.s_train(:);
SPS = round(fs_tx/BW);                 % =25
fprintf('受信: %d samp × %d ch, fs_rec=%.0f Hz | Fc=%d BW=%d SPS=%d\n', size(rxpb,1),M,fs_rec,Fc,BW,SPS);

%% ==== ① 500k→200k リサンプル（送信に合わせる）====
[p,q]=rat(fs_tx/fs_rec);               % 例 500k→200k は 2/5
rx2 = resample(rxpb, p, q);            % 各列（ch）ごとにリサンプル
N = size(rx2,1); t=(0:N-1).'/fs_tx;
fprintf('リサンプル後: %d samp @ %.0f Hz（%.2f s）\n', N, fs_tx, N/fs_tx);

%% ==== ② DDC（ダウンコンバート）＋ RRC整合 → ベースバンド25ch ====
rrc = rrc_time_domain(BW, Ncycle, Alpha, fs_tx);
bad=~isfinite(rrc);
if any(bad), val=Alpha/sqrt(2)*((1+2/pi)*sin(pi/(4*Alpha))+(1-2/pi)*cos(pi/(4*Alpha))); rrc(bad)=val; end
rrc=rrc(:)/sqrt(sum(abs(rrc).^2)); gd=Ncycle*SPS;
lo = exp(-1i*2*pi*Fc*t);               % 局部発振
rxbb = zeros(N+length(rrc)-1, M);
for i=1:M
    bb = rx2(:,i).*lo;                 % ベースバンドへ
    rxbb(:,i) = conv(bb, rrc);         % 受信整合RRC（＝LPF）
end

%% ==== ③ 既知symbol列で同期（データ先頭を探す）====
% 送信ベースバンドを再構成（最初の1スロットぶんで十分）
Lsync = min(4600, numel(symbol));      % 1スロット=4600シンボル
up=zeros(Lsync*SPS,1); up(1:SPS:end)=symbol(1:Lsync);
txbb = conv(up, rrc);
% 最強chで相互相関
pw = sum(abs(rxbb).^2,1); [~,ic]=max(pw);   % エネルギー最大ch
Lc = size(rxbb,1)+length(txbb)-1; Lp=2^nextpow2(Lc);
xc = ifft(fft(rxbb(:,ic),Lp).*conj(fft(txbb,Lp)));
[~,lag]=max(abs(xc));                   % rxbb が txbb に対して lag だけ進む
fprintf('同期: 最強ch=%d, 相関ピーク lag=%d（%.3f s）\n', ic, lag, lag/fs_tx);

% symbol-1 のサンプリング位置（txbbの先頭=up先頭+RRC群遅延）
base = lag + gd;                        % 1-based目安
% ±SPS で微調整（trainingとの相関最大化, 最強ch）
best=-inf; off=base;
for d=-SPS:SPS
    idx = base+d + (0:numel(s_train)-1)*SPS;
    if idx(1)<1 || idx(end)>size(rxbb,1), continue; end
    r = rxbb(idx,ic);
    a = (s_train'*r)/(s_train'*s_train);
    if abs(a)<eps, continue; end
    v = sum(abs(s_train).^2)/max(sum(abs(s_train-r/a).^2),eps);
    if v>best, best=v; off=base+d; end
end
fprintf('微調整後サンプリング開始: %d（training整合OSNR %.1f dB）\n', off, 10*log10(best));

%% ==== ④ シンボルレートでサンプリング → R_sym [Nsym×25] ====
Nsym = numel(symbol);
idxs = off + (0:Nsym-1)*SPS;
val = idxs>=1 & idxs<=size(rxbb,1);
Nsym = nnz(val); idxs=idxs(val);
Rsym = rxbb(idxs, :);                   % [Nsym×25]
sym_tx = symbol(1:Nsym);
fprintf('サンプリング: %d シンボル取得\n', Nsym);

% トレーニング位置（[train600 data4000]×8 の各スロット先頭600）
slot=4600; tl=600;
tr_idx=[]; for k=0:7, s0=k*slot; if s0+tl<=Nsym, tr_idx=[tr_idx, s0+(1:tl)]; end, end %#ok<AGROW>

%% ==== ⑤ トレーニングで各ch同相化 → MRC合成（等化なしの素の星座図）====
a=zeros(1,M); eb=zeros(1,M);
for i=1:M
    ri=Rsym(tr_idx,i); si=sym_tx(tr_idx);
    a(i)=(si'*ri)/(si'*si);
    eb(i)=mean(abs(si-ri/a(i)).^2);
end
X = Rsym ./ a;                          % 各chを同相化（振幅・位相そろえ）
w = 1./max(eb,eps); w=w/sum(w);         % MRC重み（誤差逆数）
comb = X * w.';                         % 合成（1本）

%% ==== 診断プロット ====
figure('Name','復調フロントエンド検証','Position',[60 60 1100 720]);
% スペクトル（DDC後, 合成前の1ch）
subplot(2,3,1);
Nf=2^nextpow2(N); F=fft(rx2(:,ic).*lo,Nf); f=(-Nf/2:Nf/2-1)*fs_tx/Nf;
plot(f/1e3, 20*log10(fftshift(abs(F))+eps)); xlim([-20 20]); grid on;
xlabel('周波数 [kHz]'); ylabel('dB'); title('DDC後スペクトル（0付近に集中すべき）');
% 同期相関
subplot(2,3,2);
plot((0:Lc-1)/fs_tx, abs(xc(1:Lc))); grid on; xlabel('時間 [s]'); ylabel('|相関|');
title(sprintf('同期相関（ピーク=データ先頭, ch%d）',ic));
% 各ch training OSNR
subplot(2,3,3);
bar(10*log10(1./max(eb,eps))); grid on; xlabel('ch'); ylabel('training OSNR [dB]');
title('各受波器の素の品質（同相化後）');
% 生1ch星座図
subplot(2,3,4);
di=sym_tx((tr_idx(end)+1):end);         % データ区間（検定用, 全スロットのデータ）
xx=X((tr_idx(end)+1):end, ic);
plot(real(xx),imag(xx),'.','MarkerSize',3); hold on; grid on; axis equal;
plot([1 -1 1 -1]/sqrt(2),[1 1 -1 -1]/sqrt(2),'r+','MarkerSize',12,'LineWidth',2);
title(sprintf('生 ch%d 星座図（等化前・ISIで広がる）',ic)); L=3; xlim([-L L]); ylim([-L L]);
% MRC合成星座図
subplot(2,3,5);
cc=comb((tr_idx(end)+1):end);
plot(real(cc),imag(cc),'.','MarkerSize',3); hold on; grid on; axis equal;
plot([1 -1 1 -1]/sqrt(2),[1 1 -1 -1]/sqrt(2),'r+','MarkerSize',12,'LineWidth',2);
o=10*log10(sum(abs(di).^2)/max(sum(abs(di-cc/((di'*cc)/(di'*di))).^2),eps));
title(sprintf('MRC合成 星座図（等化前）OSNR=%.1fdB',o)); L=3; xlim([-L L]); ylim([-L L]);
% 時間方向の位相（周波数ずれ確認）
subplot(2,3,6);
ph=unwrap(angle(comb(tr_idx)./sym_tx(tr_idx)));
plot(ph); grid on; xlabel('training シンボル'); ylabel('位相 [rad]');
title('残留位相の推移（傾き=周波数ずれ）');
sgtitle('受信フロントエンド：QPSK4点が見えれば前段OK → 次に等化器','FontWeight','bold');

fprintf('\n確認:\n');
fprintf(' ・DDC後スペクトルが0kHz付近に集中しているか\n');
fprintf(' ・MRC合成の星座図に4点の塊が見えるか（ISIで広がっていても塊があればOK）\n');
fprintf(' ・残留位相が直線的に傾いていたら周波数ずれ → 次段で補正が要る\n');
