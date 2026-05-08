% BUCK 2P2Z compensator design — GNU Octave (requires: pkg install -forge control)
% Run: octave BUCK_CNTRL_2P2Z_octave.m

more off
pkg load control

clear all
clc

L = 150e-6;
C = 30e-6;
R = 8;
rL = 0.055;
rC = 0.001;
Vo = 12;
Vin = 24;
rDS = 0.036;
Vfwd = 0.85;
Io = Vo/R;
iL = Io;
Du = (Vfwd+iL*rL+Vo)/(Vin-iL*rDS+Vfwd);
RB = 100000;
RL = 6800;
Vref_adc = 3.3;
MAX_VSNS = Vref_adc*((RB+RL)/RL);
Hv = (RL/(RB+RL))/Vref_adc;

fsw = 100e3;

s = tf('s');

GVoD = ((R*(C*rC*s + 1)*(Vfwd + Vin - iL*rDS))/(R + rL + Du*rDS + L*s + C*L*R*s^2 + C*L*rC*s^2 + C*R*rC*s + C*R*rL*s + C*rC*rL*s + C*Du*R*rDS*s + C*Du*rC*rDS*s));

GLoop_v = GVoD*Hv;
% Octave bode() needs an explicit rad/s vector; MATLAB allows {wmin,wmax}
w_bode = logspace(log10(10), log10(1e6), 1000);
[mag, phase, w] = bode(GLoop_v, w_bode);

mag = squeeze(mag);
phase = squeeze(phase);

[peakMag, idx] = max(mag(:));
w_res = w(idx);
f_res = w_res/(2*pi);
mag_res_dB = 20*log10(peakMag);

p = pole(GLoop_v);
z = zero(GLoop_v);

fc_gen = 5000;
wc_gen = fc_gen*2*pi;
targ_PM_v = 55;

% Evaluate GLoop_v(j*wc) explicitly via numerator/denominator polynomials to
% match MATLAB's evalfr(GLoop_v, j*wc) behaviour as closely as possible.
[num_loop, den_loop] = tfdata(GLoop_v, "v");
s_eval = 1i * wc_gen;
gain_phase_complex = polyval(num_loop, s_eval) / polyval(den_loop, s_eval);

gain1 = abs(gain_phase_complex);
phase1 = angle(gain_phase_complex) * 180/pi;

pc_v = targ_PM_v - phase1 - 180;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
fp0_1 = 5000;
fp1_1 = 5.3e6;
fp2_1 = 50000;
fz1_1 = 2300;
fz2_1 = 1690;

wp0_1 = 2*pi*fp0_1;
wp1_1 = 2*pi*fp1_1;
wp2_1 = 2*pi*fp2_1;
wz1_1 = 2*pi*fz1_1;
wz2_1 = 2*pi*fz2_1;

Gcv = (wp0_1*(s/wz1_1 + 1)*(s/wz2_1 + 1))/(s*(s/wp1_1 + 1)*(s/wp2_1 + 1));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Ts = 10e-6;

Tv1 = Gcv*Hv*GVoD;

% ============================================================================
% Manual gain/phase margins for continuous open-loop Tv1 (Gcv * Hv * GVoD)
% using your definitions:
%  - Gain margin:  GM_dB = 0 dB - mag_dB at phase = -180 deg
%  - Phase margin: PM_deg = phase_deg at 0 dB + 180 deg
% ============================================================================
w_margin = logspace(log10(10), log10(1e6), 5000);  % rad/s grid
[mag_loop, phase_loop] = bode(Tv1, w_margin);
mag_loop = squeeze(mag_loop);
phase_loop = squeeze(phase_loop);
mag_db = 20*log10(mag_loop);
phase_deg = phase_loop;

% Gain crossover (|L| = 1 => 0 dB)
wgc_Tv1 = NaN;
ph_at_wgc = NaN;
for k = 1:(length(w_margin)-1)
  if ( (mag_db(k) >= 0 && mag_db(k+1) <= 0) || (mag_db(k) <= 0 && mag_db(k+1) >= 0) )
    % Linear interpolation in dB
    wgc_Tv1 = interp1([mag_db(k), mag_db(k+1)], [w_margin(k), w_margin(k+1)], 0);
    ph_at_wgc = interp1([w_margin(k), w_margin(k+1)], [phase_deg(k), phase_deg(k+1)], wgc_Tv1);
    break;
  endif
endfor

% Phase crossover (phase = -180 deg)
wpc_Tv1 = NaN;
mag_db_at_wpc = NaN;
phi_plus_180 = phase_deg + 180;
for k = 1:(length(w_margin)-1)
  if ( (phi_plus_180(k) >= 0 && phi_plus_180(k+1) <= 0) || (phi_plus_180(k) <= 0 && phi_plus_180(k+1) >= 0) )
    wpc_Tv1 = interp1([phi_plus_180(k), phi_plus_180(k+1)], [w_margin(k), w_margin(k+1)], 0);
    mag_db_at_wpc = interp1([w_margin(k), w_margin(k+1)], [mag_db(k), mag_db(k+1)], wpc_Tv1);
    break;
  endif
endfor

% Your definitions:
if (!isnan(ph_at_wgc))
  PM_Tv1 = ph_at_wgc + 180;
else
  PM_Tv1 = NaN;
endif

if (!isnan(mag_db_at_wpc))
  GM_Tv1_dB = 0 - mag_db_at_wpc;
else
  GM_Tv1_dB = NaN;
endif



Tv_d1 = c2d(Tv1, Ts);
Gv_d1 = c2d(Gcv, Ts, 'tustin');
Gv_d2 = c2d(Gcv, Ts, 'zoh');

% margin() returns: [Gm_linear, Pm_deg, W_phase_crossover, W_gain_crossover] (rad/s)
%   Pm at gain crossover |L|=1 (W_gain_crossover); Gm at phase crossover -180 deg (W_phase_crossover).

[Gm_c, Pm_c, Wpc_c, Wgc_c] = margin(GVoD);
if (isempty(Wgc_c) || isnan(Wgc_c)), str_wgc_c = 'n/a'; else str_wgc_c = sprintf('%.5g Hz  (%.5g rad/s)', Wgc_c/(2*pi), Wgc_c); endif
if (isempty(Wpc_c) || isnan(Wpc_c)), str_wpc_c = 'n/a'; else str_wpc_c = sprintf('%.5g Hz  (%.5g rad/s)', Wpc_c/(2*pi), Wpc_c); endif
if (isempty(Gm_c) || isnan(Gm_c)), str_gm_c = 'n/a';
elseif (isinf(Gm_c) && Gm_c > 0), str_gm_c = 'Inf dB';
elseif (Gm_c > 0), str_gm_c = sprintf('%.2f dB', 20*log10(Gm_c));
else str_gm_c = sprintf('%.2f dB', 20*log10(max(Gm_c, realmin))); endif




figure();
margin(GVoD);
subplot(2, 1, 1);
title({'Open-loop plant GVoD (continuous)'; ...
       sprintf('Pm = %.2f deg @ %s', Pm_c, str_wgc_c); ...
       sprintf('Gm = %s @ %s', str_gm_c, str_wpc_c)});

% ---- Manual margins for discrete-time open-loop Tv_d1 using your definitions ----
w_nyq = pi / Ts;
w_disc = logspace(log10(10), log10(0.999*w_nyq), 5000);  % rad/s grid up to Nyquist
[mag_d, phase_d] = bode(Tv_d1, w_disc);
mag_d = squeeze(mag_d);
phase_d = squeeze(phase_d);
mag_db_d = 20*log10(mag_d);
phase_deg_d = phase_d;

% Gain crossover (|L| = 1 => 0 dB)
wgc_d = NaN; ph_at_wgc_d = NaN;
for k = 1:(numel(w_disc)-1)
  if ((mag_db_d(k) >= 0 && mag_db_d(k+1) <= 0) || (mag_db_d(k) <= 0 && mag_db_d(k+1) >= 0))
    wgc_d = interp1([mag_db_d(k), mag_db_d(k+1)], [w_disc(k), w_disc(k+1)], 0);
    ph_at_wgc_d = interp1([w_disc(k), w_disc(k+1)], [phase_deg_d(k), phase_deg_d(k+1)], wgc_d);
    break;
  endif
endfor

% Phase crossover (phase = -180 deg)
wpc_d = NaN; mag_db_at_wpc_d = NaN;
phi_plus_180_d = phase_deg_d + 180;
for k = 1:(numel(w_disc)-1)
  if ((phi_plus_180_d(k) >= 0 && phi_plus_180_d(k+1) <= 0) || (phi_plus_180_d(k) <= 0 && phi_plus_180_d(k+1) >= 0))
    wpc_d = interp1([phi_plus_180_d(k), phi_plus_180_d(k+1)], [w_disc(k), w_disc(k+1)], 0);
    mag_db_at_wpc_d = interp1([w_disc(k), w_disc(k+1)], [mag_db_d(k), mag_db_d(k+1)], wpc_d);
    break;
  endif
endfor

if (!isnan(ph_at_wgc_d))
  PM_d = ph_at_wgc_d + 180;
else
  PM_d = NaN;
endif

if (!isnan(mag_db_at_wpc_d))
  GM_d_dB = 0 - mag_db_at_wpc_d;
else
  GM_d_dB = NaN;
endif



figure();
bode(Tv_d1, w_disc);
subplot(2, 1, 1);
title({'Discrete open-loop Bode (Tv\_d1), 0 to Nyquist rad/s'; ...
       sprintf('PM = %.2f deg @ %.4g Hz', PM_d, wgc_d/(2*pi)); ...
       sprintf('GM = %.2f dB @ %.4g Hz', GM_d_dB, wpc_d/(2*pi))});



VoVref = (1/Hv)*((Gcv*Hv*GVoD)/(1 + Gcv*Hv*GVoD));
sys_step = minreal(Vo*Hv*VoVref);
% Default step() time horizon is often ~seconds; this loop settles in sub-ms — use explicit t.
t_step = linspace(0, 100e-4, 2000);
figure();
step(sys_step, t_step);
title('Closed-loop step response');
grid on;

% figure();
% step(Vo*feedback(Tv_d1, 1));

drawnow();
pause(0.5);

% Type 1 - 3p2z Begin
[num_digital, den_digital] = tfdata(Gv_d1, 'v');
% disp('Digital Control Coefficients:');
disp(['#define      B0_c_v  ', num2str(num_digital(1))]);
disp(['#define      B1_c_v  ', num2str(num_digital(2))]);
disp(['#define      B2_c_v  ', num2str(num_digital(3))]);
disp(['#define      B3_c_v  ', num2str(num_digital(4))]);
disp(['#define      A1_c_v  ', num2str(-1*den_digital(2))]);
disp(['#define      A2_c_v  ', num2str(-1*den_digital(3))]);
disp(['#define      A3_c_v  ', num2str(-1*den_digital(4))]);
% Type 1 - 3p2z End
