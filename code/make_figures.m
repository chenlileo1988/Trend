function make_figures( ...
    X_berlin, ...
    X_beijing, ...
    K, ...
    h, ...
    B_fig, ...
    Phi, ...
    b_block)

    panels = { ...
        'Berlin' , X_berlin , 1 , 'January' ; ...
        'Berlin' , X_berlin , 7 , 'July'    ; ...
        'Beijing', X_beijing, 1 , 'January' ; ...
        'Beijing', X_beijing, 7 , 'July'    };

    nPan = size(panels,1);

    res = repmat(struct( ...
        'city',    '', ...
        'month',   '', ...
        'yrs',     [], ...
        'v_hat',   [], ...
        'pw_lo',   [], ...
        'pw_hi',   [], ...
        'sup_lo',  [], ...
        'sup_hi',  [], ...
        'qsup',    0), nPan, 1);

    for p = 1:nPan

        cityName = panels{p,1};
        Xp       = panels{p,2};
        u0       = panels{p,3};
        monLabel = panels{p,4};

        [Tp,~] = size(Xp);

        tau = ((1:Tp).') / Tp;

        yrs = (2024 - Tp + 1) + (0:Tp-1).';

        Tclip = ceil(h * Tp);

        interior = (Tclip+1):(Tp-Tclip);

        mu_full = smooth_full_surface(Xp, tau, K, h, Phi);

        resid = Xp - mu_full;

        v_hat = zeros(Tp,1);

        for t = 1:Tp

            [~,v] = lq_fourier( ...
                Xp, tau, tau(t), u0, K, h, Phi);

            v_hat(t) = v;
        end

        fprintf('[%s, %s] Bootstrap...\n', cityName, monLabel);

        v_boot = nan(B_fig, Tp);

        starts = 1:(Tp-b_block+1);

        nblk = ceil(Tp / b_block);

        for bi = 1:B_fig

            st = starts(randi(numel(starts), nblk, 1));

            idx = zeros(nblk*b_block,1);

            for j = 1:nblk

                idx((j-1)*b_block + (1:b_block)) = ...
                    st(j) + (0:b_block-1);
            end

            idx = idx(1:Tp);

            Xstar = mu_full + resid(idx,:);

            for t = 1:Tp

                [~,vs] = lq_fourier( ...
                    Xstar, tau, tau(t), u0, K, h, Phi);

                v_boot(bi,t) = vs;
            end
        end

        sd_v = std(v_boot, 0, 1, 'omitnan').';

        v_hat_dec = 10 * v_hat;
        sd_dec    = 10 * sd_v;

        pw_lo = v_hat_dec - 1.96 * sd_dec;
        pw_hi = v_hat_dec + 1.96 * sd_dec;

        v_centre = bsxfun( ...
            @minus, ...
            v_boot, ...
            mean(v_boot,1,'omitnan'));

        sd_v_safe = max(sd_v, 1e-12);

        Tstar = max( ...
            bsxfun( ...
                @rdivide, ...
                abs(v_centre(:,interior)), ...
                sd_v_safe(interior).'), ...
            [], 2, 'omitnan');

        Tstar = Tstar(isfinite(Tstar));

        qsup = quantile(Tstar, 0.95);

        sup_lo = nan(Tp,1);
        sup_hi = nan(Tp,1);

        sup_lo(interior) = ...
            v_hat_dec(interior) - qsup * sd_dec(interior);

        sup_hi(interior) = ...
            v_hat_dec(interior) + qsup * sd_dec(interior);

        res(p).city   = cityName;
        res(p).month  = monLabel;
        res(p).yrs    = yrs;
        res(p).v_hat  = v_hat_dec;
        res(p).pw_lo  = pw_lo;
        res(p).pw_hi  = pw_hi;
        res(p).sup_lo = sup_lo;
        res(p).sup_hi = sup_hi;
        res(p).qsup   = qsup;
    end

    %% ================================================================
    %% Figure 1
    %% ================================================================

    fig1 = figure('Visible', 'on');
    flabels = {'(a)', '(b)', '(c)', '(d)'};
    set(fig1, 'Position', [100 100 1180 860]);

    for p = 1:nPan

        subplot(2,2,p);

        hold on;

        yrs = res(p).yrs;

        fill( ...
            [yrs; flipud(yrs)], ...
            [res(p).pw_lo; flipud(res(p).pw_hi)], ...
            [0.55 0.75 0.95], ...
            'FaceAlpha', 0.45, ...
            'EdgeColor', 'none');

        plot(yrs, zeros(size(yrs)), '--k');

        plot( ...
            yrs, ...
            res(p).v_hat, ...
            'b-', ...
            'LineWidth', 1.5);

        xlabel('Year');
        ylabel('Warming speed (^oC / decade)');
        xlim([1901,2024]);
        title(sprintf( ...
            '%s %s, %s', ...
            flabels{p},...
            res(p).city, ...
            res(p).month));

        grid on;
        box on;

        hold off;
    end

    print(fig1, 'ci_warming_speed.png', '-dpng', '-r300');

 
end