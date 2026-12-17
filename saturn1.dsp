declare name "Saturn 1";
declare author "VibeCoded";
declare version "1.0";

import("stdfaust.lib");

// --- Слайдеры и переключатели ---
bitshift   = hslider("[01]Input BitShift (bits)", 0, -4, 4, 1);
s2         = hslider("[02]2nd Harmonic (Octave)", 0, -1, 1, 0.01);
s3         = hslider("[03]3rd Harmonic (12th)", 0, -1, 1, 0.01);
s4         = hslider("[04]4th Harmonic (2 Oct)", 0, -1, 1, 0.01);
s5         = hslider("[05]5th Harmonic (2 Oct + Maj 3rd)", 0, -1, 1, 0.01);
s6         = hslider("[06]6th Harmonic (2 Oct + 5th)", 0, -1, 1, 0.01);
s7         = hslider("[07]7th Harmonic (2 Oct + min 7th)", 0, -1, 1, 0.01);
adaa_on    = checkbox("[08]ADAA-1 Anti-Aliasing");
hilbert_on = checkbox("[09]Hilbert Env Normalization");
noise_db   = hslider("[10]Hilbert Noise Floor (dB)", -48, -80, -12, 1);

// --- Коэффициенты и гейны ---
in_gain = 2.0 ^ bitshift;
out_gain = 2.0 ^ (-bitshift);
g2 = s2 * 0.25; g3 = s3 * 0.25; g4 = s4 * 0.25;
g5 = s5 * 0.25; g6 = s6 * 0.25; g7 = s7 * 0.25;
noise_floor = 10.0 ^ (noise_db / 20.0);
EPS = 0.00001;

// --- Фильтр Гильберта (90° сдвиг фаз) ---
ap2(c, x) = y letrec {
    'y = c * (x - y') + x'';
};

hilbert(x) = i3, q_delayed, env with {
    i3 = x : ap2(0.6923878) : ap2(0.9360654322959) : ap2(0.9882295226860) : ap2(0.9987488452737);
    q3 = x : ap2(0.4021921162426) : ap2(0.8561710882420) : ap2(0.9722909545651) : ap2(0.9952884791278);
    q_delayed = q3';
    env = sqrt(i3 * i3 + q_delayed * q_delayed);
};

// --- Полиномы Чебышёва T2..T7 ---
cheb_f(x) = g2*t2 + g3*t3 + g4*t4 + g5*t5 + g6*t6 + g7*t7 with {
    x2 = x*x; x3 = x2*x; x4 = x2*x2;
    x5 = x4*x; x6 = x3*x3; x7 = x6*x;
    t2 = 2*x2;
    t3 = 4*x3 - 3*x;
    t4 = 8*x4 - 8*x2;
    t5 = 16*x5 - 20*x3 + 5*x;
    t6 = 32*x6 - 48*x4 + 18*x2;
    t7 = 64*x7 - 112*x5 + 56*x3 - 7*x;
};

// --- Первообразная F(x) для ADAA-1 ---
cheb_F(x) = g2*F2 + g3*F3 + g4*F4 + g5*F5 + g6*F6 + g7*F7 with {
    x2 = x*x; x3 = x2*x; x4 = x2*x2;
    x5 = x4*x; x6 = x3*x3; x7 = x6*x; x8 = x4*x4;
    F2 = (2.0/3.0)*x3;
    F3 = x4 - 1.5*x2;
    F4 = 1.6*x5 - (8.0/3.0)*x3;
    F5 = (8.0/3.0)*x6 - 5.0*x4 + 2.5*x2;
    F6 = (32.0/7.0)*x7 - 9.6*x5 + 6.0*x3;
    F7 = 8.0*x8 - (56.0/3.0)*x6 + 14.0*x4 - 3.5*x2;
};

// --- Обработка одного канала ---
channel_proc(in_sig) = out_sig with {
    raw = in_sig * in_gain;
    hi = hilbert(raw) : _, !, !;
    env = hilbert(raw) : !, !, _;

    dry = select2(hilbert_on == 1, raw, hi);
    norm = select2(env > noise_floor, 0.0, hi / max(env, 1e-12));
    x_norm = max(-1.1, min(1.1, norm));
    x_raw = max(-1.2, min(1.2, raw));

    x = select2(hilbert_on == 1, x_raw, x_norm);
    scale = select2(hilbert_on == 1, 1.0, env);

    F0 = cheb_F(x);
    diff = x - x';
    harm_adaa = select2(abs(diff) < EPS, (F0 - F0') / select2(abs(diff) < EPS, 1.0, diff), cheb_f(0.5 * (x + x')));
    harm_raw = cheb_f(x);

    harm = select2(adaa_on == 1, harm_raw, harm_adaa);
    out_sig = (dry + harm * scale) * out_gain;
};

process = channel_proc, channel_proc;
