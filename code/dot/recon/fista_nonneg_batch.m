function [X, info] = fista_nonneg_batch(H, g, lams, lmax, delta, cap, check_every)
% FISTA_NONNEG_BATCH  Non-negative Tikhonov: for every lam in lams solve
%     min_x 0.5 x'(H + lam I) x - g'x   s.t. x >= 0          (H = J'J, g = J'y)
% with FISTA run TO CONVERGENCE. All lambdas are iterated together as the columns of one matrix (so H is applied as a
% BLAS-3 product); each column has its own step size, momentum, restart and stopping test, and leaves the active block
% when it has converged.
%
% Algorithm (per column j): FISTA with gradient-based adaptive restart on the equivalent Jacobi-scaled problem
%     z = D_j^(1/2) x,  D_j = diag(H) + lam_j        (z >= 0 <=> x >= 0; same minimiser x*)
%     objective 0.5 z'(D_j^-1/2 (H + lam_j I) D_j^-1/2) z - (D_j^-1/2 g)'z,   step 1 / Lz_j,
%     Lz_j = largest eigenvalue of the scaled Hessian (eigs, x (1 + 1e-10)); z_{k+1} = max(y_k - grad / Lz_j, 0);
%     momentum t_{k+1} = (1 + sqrt(1 + 4 t_k^2)) / 2; restart (t = 1, y = z_{k+1}) when (y_k - z_{k+1})'(z_{k+1} - z_k) > 0.
% Stopping rule (checked every check_every iterations, in the ORIGINAL x-space so that it does not depend on the scaling):
%     ||G(x)|| <= (delta / 2) * lam_j * ||x||,  G(x) = L (x - max(x - (H x + lam_j x - g) / L, 0)),  L = lmax + lam_j.
%     The objective is lam_j-strongly convex, hence ||x - x*|| <= 2 ||G(x)|| / lam_j <= delta ||x||: the returned x is
%     certified to be within a relative distance delta of the exact minimiser, so lambda "really acts".
% H * W is evaluated exactly; when the iterates are mostly zero only a cached column block H(:, S) is used (hmul).
% A column that reaches cap iterations without meeting the rule is returned with converged = false (reported; G3).
%   [X, info] = fista_nonneg_batch(H, g, lams, lmax, delta, cap, check_every)
%   info: iters (1 x N), converged (1 x N), restarts (1 x N), cert (1 x N; the certified bound 2||G||/(lam ||x||)),
%         Lz (1 x N), t_eig_s, t_iter_s
if nargin < 7 || isempty(check_every), check_every = 10; end
n = numel(g); N = numel(lams); lams = lams(:)'; dH = diag(H);
Dm = sqrt(dH + lams);                                       % n x N
t0 = tic; Lz = zeros(1, N);
for j = 1:N
    d = Dm(:, j); Hs = (H ./ d) ./ d'; Hs(1:n+1:end) = Hs(1:n+1:end) + (lams(j) ./ d.^2)';
    Lz(j) = eigs((Hs + Hs') / 2, 1, 'largestreal') * (1 + 1e-10);
end
clear Hs
info.t_eig_s = toc(t0); t1 = tic;
G0 = g ./ Dm;
Z = zeros(n, N); Y = Z; T = ones(1, N); active = true(1, N); iters = zeros(1, N); conv = false(1, N); nres = zeros(1, N); cert = inf(1, N);
C = struct('S', false(n, 1), 'Hs', [], 'n_rebuild', 0);        % cached column block H(:, S) for sparse iterates
for it = 1:cap
    a = find(active);
    Ya = Y(:, a); Da = Dm(:, a); Za = Z(:, a);
    [HW, C] = hmul(H, Ya ./ Da, C);
    grad = HW ./ Da + (lams(a) ./ Da.^2) .* Ya - G0(:, a);
    Zn = max(Ya - grad ./ Lz(a), 0);
    rs = sum((Ya - Zn) .* (Zn - Za), 1) > 0;
    Tn = (1 + sqrt(1 + 4 * T(a).^2)) / 2;
    Yn = Zn + ((T(a) - 1) ./ Tn) .* (Zn - Za);
    Yn(:, rs) = Zn(:, rs); Tn(rs) = 1;
    Z(:, a) = Zn; Y(:, a) = Yn; T(a) = Tn; nres(a) = nres(a) + rs; iters(a) = it;
    if mod(it, check_every) == 0 || it == cap
        Xa = Zn ./ Da; L = lmax + lams(a);
        [HX, C] = hmul(H, Xa, C);
        Gm = L .* (Xa - max(Xa - (HX + lams(a) .* Xa - g) ./ L, 0));
        cert(a) = 2 * vecnorm(Gm) ./ (lams(a) .* max(vecnorm(Xa), realmin));
        ok = cert(a) <= delta;
        conv(a(ok)) = true; active(a(ok)) = false;
        if ~any(active), break; end
    end
end
X = Z ./ Dm;
info.t_iter_s = toc(t1); info.iters = iters; info.converged = conv; info.restarts = nres; info.cert = cert; info.Lz = Lz;
info.delta = delta; info.cap = cap; info.check_every = check_every; info.n_cap_hit = nnz(~conv); info.n_hsub_rebuild = C.n_rebuild;
end

function [R, C] = hmul(H, W, C)
% H * W, exact. When the rows of W that hold any non-zero (the union support of the non-negative iterates) cover less than
% 40 % of the rows, R = H(:, S) * W(S, :) with S a cached superset of that support: H(:, S) is re-extracted only when the
% support leaves S (then S = current support). Otherwise a dense BLAS-3 product. Rows of W outside S are exactly zero,
% so R equals H * W up to summation order.
nz = any(W ~= 0, 2);
if nnz(nz) < 0.4 * numel(nz)
    if isempty(C.Hs) || any(nz & ~C.S)
        C.S = nz; C.Hs = H(:, nz); C.n_rebuild = C.n_rebuild + 1;
    end
    R = C.Hs * W(C.S, :);
else
    R = H * W;
end
end
