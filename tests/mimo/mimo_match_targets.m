function idx = mimo_match_targets(P,G,gate)

%% Input validation

assert(ismember(size(G,1),[1 2]));

assert(all(gate>0));

%% Normalized errors

r = abs(P(:,1)-G(:,1).')/gate(1);

v = abs(P(:,2)-G(:,2).')/gate(2);

%% Matching cost

D = r.^2 + v.^2;

%% Fixed physical gates

D(r>1+1e-9 | v>1+1e-9) = Inf;

%% Dummy assignment for missed targets

D = [10*ones(1,size(G,1)); D];

%% Single target

if size(G,1)==1

    [~,i] = min(D);

    idx = i-1;

    return

end

%% Two-target optimal assignment

a = find(isfinite(D(:,1)));

b = find(isfinite(D(:,2)));

cost = D(a,1) + D(b,2).';

%% Prevent duplicate peak assignment

cost((a==b.') & (a>1)) = Inf;

%% Minimum-cost assignment

[~,k] = min(cost(:));

[i,j] = ind2sub(size(cost),k);

idx = [a(i);b(j)]-1;

end