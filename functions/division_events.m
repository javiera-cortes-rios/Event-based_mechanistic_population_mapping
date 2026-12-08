function [tPeak,hPeak,tDiv,carry] = division_events(Y,t,Rd,theta0)
R_CB = 0.10; STORE_MIN = 0.02; N_MAX = 32;
cb = Y(:,6);
pk = find(cb(2:end-1) > cb(1:end-2) & cb(2:end-1) >= cb(3:end)) + 1;
[rise,fall] = amplitudes(cb,pk,Rd.cbRefAmplitude);
tq = t(pk(rise >= R_CB & fall >= R_CB));
d = sqrt(mean(((Y - Rd.mg1State(:)')./Rd.mg1Scale(:)').^2,2));
iMin = find(d(2:end-1) < d(1:end-2) & d(2:end-1) < d(3:end)) + 1;
tMin = t(iMin);
used = false(numel(tMin),1);
tDiv = zeros(0,1); isC = false(0,1);
if mod(theta0,2*pi) > Rd.thetaPeakRef - median(diff(t))
    k0 = find(diff(d) > 0,1,'first');
    if isempty(k0), k0 = numel(d); end
    if isempty(tMin) || tMin(1) > t(k0)
        tDiv(end+1,1) = t(k0);
    else
        used(1) = true;
        tDiv(end+1,1) = tMin(1);
    end
    isC(end+1,1) = true;
end
for q = 1:numel(tq)
    k = find(tMin > tq(q) & ~used,1,'first');
    if isempty(k), continue; end
    used(k) = true;
    tDiv(end+1,1) = tMin(k);
    isC(end+1,1) = false;
end
[tDiv,ord] = sort(tDiv);
keep = rise >= STORE_MIN;
tPeak = pad(t(pk(keep)),N_MAX);
hPeak = pad(cb(pk(keep)),N_MAX);
carry = pad(double(isC(ord)),N_MAX);
tDiv = pad(tDiv,N_MAX);
end

function [rise,fall] = amplitudes(y,pk,amp)
n = numel(pk);
rise = zeros(n,1); fall = zeros(n,1);
for q = 1:n
    if q == 1, lo = 1; else, lo = pk(q-1); end
    if q == n, hi = numel(y); else, hi = pk(q+1); end
    rise(q) = (y(pk(q)) - min(y(lo:pk(q))))/amp;
    fall(q) = (y(pk(q)) - min(y(pk(q):hi)))/amp;
end
end

function v = pad(x,n)
v = nan(1,n);
m = min(numel(x),n);
v(1:m) = x(1:m);
end
