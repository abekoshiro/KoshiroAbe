function s = qpsk_gray_mod(bits)
%QPSK_GRAY_MOD  pskmod(bits,4,pi/4,'gray','InputType','bit') の代替。
%  Communications Toolbox 不要。QPSK（π/4回転・Gray符号）専用。
%
%  入力 bits : 0/1 の配列。各列を 2ビット/シンボル でマッピング（行数は偶数）。
%              各シンボルの先頭ビット（奇数行）が MSB。
%              行列ならpskmod同様に列ごとに処理（M×N → M/2×N）。
%  出力 s    : 単位振幅QPSKシンボル。
%
%  マッピング（pskmod(...,4,pi/4,'gray',...) と一致）:
%    [b0 b1]=00 -> e^{j·pi/4}    01 -> e^{j·3pi/4}
%             11 -> e^{j·5pi/4}   10 -> e^{j·7pi/4}
%  対応する硬判定復調: b0 = imag(s)<0 ,  b1 = real(s)<0  （qpsk_gray_demod 参照）
%
%  使い方（make_simple_comm_frame.m の 36-37行目を置換）:
%    s_train = qpsk_gray_mod(b_train);
%    s_data  = qpsk_gray_mod(b_data);

    if mod(size(bits,1),2) ~= 0
        error('bits の行数は 2 の倍数（2ビット/シンボル）である必要があります。');
    end
    b0 = bits(1:2:end, :);                 % 各シンボルの1ビット目（MSB）
    b1 = bits(2:2:end, :);                 % 2ビット目
    idx = 2*b0 + mod(b0 + b1, 2);          % Gray → 角度インデックス 0..3
    s = exp(1i*(pi/4 + idx*(pi/2)));       % π/4回転・単位振幅QPSK
end
