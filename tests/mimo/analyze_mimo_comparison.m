function [T,D,S90] = analyze_mimo_comparison(R,C)

%% Reproducible bootstrap

old = rng;

restore = onCleanup(@()rng(old));

rng(517,'twister');

A = [];

B = [];

%% Experiment loop

for j = 1:numel(R)

    u = R{j};

    E = u.E;

    q = C.Q(j,:);

    n = q(4);

    %% Paired frame bootstrap indices

    J = randi(n,n,1000);

    Y = zeros(n,3);

    %% Per-mode statistics

    for b = 1:3

        H = isfinite(E(:,:,1,b));

        allGT = all(H,2);

        Y(:,b) = allGT;

        %% Separation success

        if ismember(q(1),[5 6])

            r = E(:,:,3,b);

            v = E(:,:,4,b);

            good = ...
                abs(r)<=C.gate(1)+1e-9 & ...
                abs(v)<=C.gate(2)+1e-9;

            if q(1)==5

                distinct = abs( ...
                    q(2)+r(:,2)-r(:,1))>1e-9;

            else

                distinct = abs( ...
                    q(2)+v(:,2)-v(:,1))>1e-9;

            end

            Y(:,b) = allGT & ...
                all(good,2) & ...
                distinct;

        end

        %% Detection probability

        p = mean(Y(:,b));

        ci = wilson(p,n);

        %% Matched estimation errors

        e = reshape(E(:,:,:,b),[],6);

        e = e(all(isfinite(e),2),:);

        %% Bias

        bias = mean(e(:,3:4),1);

        %% RMSE

        rm = sqrt(mean(e.^2,1));

        %% Store results

        A(end+1,:) = [ ...
            j b q(2:5) ...
            nnz(H) ...
            numel(H) ...
            mean(H(:)) ...
            mean(allGT) ...
            p ci ...
            mean(u.extra(:,b)) ...
            bias ...
            rm ...
            u.post(b)];

    end

    %% Paired comparison

    for a = 1:2

        for b = a+1:3

            %% Detection probability difference

            d = Y(:,b)-Y(:,a);

            ci = interval(mean(d(J),1),n);

            row = [j a b mean(d) ci];

            %% Range and velocity RMSE difference

            for k = 3:4

                x = E(:,:,k,a);

                y = E(:,:,k,b);

                %% Common matched targets only

                ok = isfinite(x) & isfinite(y);

                x(~ok) = 0;

                y(~ok) = 0;

                f = sum(ok,2);

                X = sum(x.^2,2);

                Z = sum(y.^2,2);

                h = sum(f);

                delta = ...
                    sqrt(sum(Z)/h)-sqrt(sum(X)/h);

                %% Paired bootstrap

                den = sum(f(J),1);

                z = sqrt(sum(Z(J),1)./den) ...
                    -sqrt(sum(X(J),1)./den);

                row = [row delta interval(z,nnz(f))];

            end

            B(end+1,:) = [row h];

        end

    end

end

%% Summary table

T = array2table(A, ...
    'VariableNames',{ ...
    'ID','M','X','Input_dB','Trials','Rgt', ...
    'Hits','GT','MatchRate','AllGT', ...
    'Success','Low','High','Extra', ...
    'BiasR','BiasV', ...
    'R0','V0','R1','V1', ...
    'Az','El','Post_dB'});

T.Test = reshape(C.tags(C.Q(T.ID,1)),[],1);

T.Mode = reshape(C.mode(T.M),[],1);

%% Paired difference table

D = array2table(B, ...
    'VariableNames',{ ...
    'ID','A','B', ...
    'DeltaP','PL','PH', ...
    'DeltaR','RL','RH', ...
    'DeltaV','VL','VH', ...
    'CommonHits'});

D.ModeA = reshape(C.mode(D.A),[],1);

D.ModeB = reshape(C.mode(D.B),[],1);

%% Estimate SNR at 90 percent detection

v = nan(3,1);

for b = 1:3

    t = T(T.Test=="5B" & T.M==b,:);

    i = find(t.Success>=.9,1);

    if t.Trials(1)>1 && ~isempty(i) && i>1

        v(b) = interp1( ...
            t.Success(i-1:i), ...
            t.X(i-1:i),.9);

    end

end

S90 = table(C.mode(:),v, ...
    'VariableNames',{'Mode','SNR90_dB'});

%% Export CSV

writetable(T, ...
    fullfile(C.root,"summary.csv"));

writetable(D, ...
    fullfile(C.root,"paired.csv"));

writetable(S90, ...
    fullfile(C.root,"snr90.csv"));

end


%% Wilson confidence interval

function ci = wilson(p,n)

z = 1.96;

ci = (p+z^2/(2*n) + ...
    [-1 1]*z*sqrt( ...
    p*(1-p)/n+z^2/(4*n^2))) ...
    /(1+z^2/n);

ci = [max(0,min(p,ci(1))) ...
      min(1,max(p,ci(2)))];

end


%% Bootstrap percentile confidence interval

function ci = interval(x,n)

x = sort(x(isfinite(x)));

ci = [NaN NaN];

if n>1 && numel(x)>=950

    ci = x(ceil(numel(x)*[.025 .975]));

    ci = ci(:).';

end

end