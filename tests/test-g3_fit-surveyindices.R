library(unittest)
library(gadget3)
library(gadgetutils)
library(dplyr, warn.conflicts = FALSE)  # NB: g3_fit() calls some dplyr functions without the prefix

# Survey index broken down by age, so a regression for each age
st <- g3_stock(c(species = 'fish'), seq(10, 60, 10)) |> g3s_livesonareas(1) |> g3s_age(1, 5)
obs <- expand.grid(year = 2000:2005, step = 1L, age = 2:4)
obs$number <- runif(nrow(obs)) * 1e4

actions <- list(
    g3a_time(2000, 2005, c(6, 6)),
    g3a_initialconditions_normalcv(st),
    g3a_growmature(st, g3a_grow_impl_bbinom(maxlengthgroupgrowth = 2L)),
    g3a_naturalmortality(st),
    g3a_renewal_normalcv(st),
    g3a_age(st),
    g3a_predate_fleet(g3_fleet('comm') |> g3s_livesonareas(1), list(st),
        suitabilities = g3_suitability_exponentiall50(0.2, 30),
        catchability_f = g3a_predate_catchability_numberfleet(10)),
    g3l_understocking(list(st), nll_breakdown = TRUE),
    g3l_abundancedistribution("surv_SI", obs, stocks = list(st),
        function_f = g3l_distribution_surveyindices_log(alpha = NULL, beta = 1),
        report = TRUE, nll_breakdown = TRUE),
    NULL )
actions <- c(actions, list(g3a_report_detail(actions)))
model <- g3_to_r(actions)

params <- attr(g3_to_tmb(actions), 'parameter_template') |>
    g3_init_val("fish.Linf", 60) |>
    g3_init_val("fish.K", 0.3) |>
    g3_init_val("fish.init.scalar", 1000) |>
    g3_init_val("fish.rec.scalar", 1000) |>
    g3_init_val("fish.init.#", 1) |>
    g3_init_val("fish.rec.#", 1) |>
    g3_init_val("fish.M.#", 0.2) |>
    g3_init_val("fish.walpha", 1e-5) |>
    g3_init_val("fish.wbeta", 3) |>
    g3_init_val("fish.bbin", 10) |>
    g3_init_val("recage", 1)

ok_group("sidat: A row for each age", {
    fit <- suppressWarnings(g3_fit(model, params))
    ok(ut_cmp_identical(sort(unique(fit$sidat$age)), c("age2", "age3", "age4")), "age column kept")
    ok(ut_cmp_identical(nrow(fit$sidat), nrow(obs)), "A row for each observation")
})

r <- attributes(model(params$value))
if ("adist_surveyindices_log_surv_SI_model__regression" %in% names(r)) {
    ok_group("sidat: __regression gives an intercept & slope for each age", {
        fit <- suppressWarnings(g3_fit(model, params))
        reg <- r$adist_surveyindices_log_surv_SI_model__regression
        for (age in c("age2", "age3", "age4")) {
            x <- fit$sidat[fit$sidat$age == age,]
            ok(ut_cmp_equal(unique(x$intercept), reg["intercept", age]), paste0(age, ": intercept from __regression"))
            ok(ut_cmp_equal(unique(x$slope), reg["slope", age]), paste0(age, ": slope from __regression"))
        }
    })
} else {
    ok(TRUE, "skip: gadget3 doesn't report __regression")
}

retro_params <- params
retro_params$value$retro_years <- 2
r <- attributes(model(retro_params$value))
if (any(is.nan(r$adist_surveyindices_log_surv_SI_model__num))) {
    ok_group("retro_years: Time points the model didn't reach are dropped", {
        fit <- suppressWarnings(g3_fit(model, retro_params))
        ok(ut_cmp_identical(range(fit$sidat$year), c(2000L, 2003L)), "sidat: Years the model reached")
        ok(!any(is.nan(fit$sidat$number)), "sidat: No NaN model values")
        ok(!any(is.nan(fit$sidat$predicted)), "sidat: No NaN predictions")
    })
} else {
    ok(TRUE, "skip: gadget3 doesn't report NaN for time points the model didn't reach")
}
