# How the fairness analyses relate to the figures

## Trial-level tests

The [analysis script](../code/BehavioralMainAnalyses_Figures.Rmd) starts with 12,494 recorded decisions. Two runs had at least 12 missed responses out of 48. Removing their 64 recorded decisions leaves 12,430 trials from 138 participants.

The earlier trial-level figure used random intercepts alone, nominal fractions and all 12,494 decisions. Figure 2 shows the revised primary moderation tests. Each binomial mixed model relates acceptance to the standardized actual offer fraction (`offer / endowment`), one mean-centered Emotion Regulation of Others and Self (EROS) subscale and their interaction. Participants have random intercepts and fairness slopes. Three-way tests add social context (human versus computer) and all lower-order terms.

For other-directed emotion worsening, the interaction was 0.887 per EROS point. Figure 2A multiplies each estimate and its confidence limits by the corresponding subscale SD. One SD of worsening corresponds to a 0.436 increase in the log-odds slope per SD of fairness. Figure 2B shows predicted acceptance probabilities. Neither the trial-level nor the participant-level association survived Bonferroni correction across four subscales (adjusted p = .165 and .141, respectively).

## Saved participant slopes

The [participant table](../data/Kos_sublevel_df.csv) contains the slopes used for inference. Participant regressions use `slope_all` and `diff_slope` and adjust for age and gender. Supplemental Figure 2 shows the adjusted all-trial slope with its mean restored. The context-dependent imaging models used the centered saved difference, `diff_slope = slope_social - slope_nonsocial`.

The script separately recomputes slopes for comparison. Both slope procedures use nominal offer fractions (.05, .10, .25, .50), which can differ from actual fractions because offers were in whole dollars. The original procedure fit slopes before restricting the sample to the final 138 participants. The separate check starts with those participants and removes the two low-response runs before fitting slopes to 12,430 trials.

The archived report gives saved-versus-recomputed correlations of .99935 for all trials and .99522 for the difference score. The largest absolute difference in the latter was 9.32 slope units. The comparison does not isolate the cause of these differences. The check leaves the saved slopes unchanged.

## Figure presentation

Figure 3B illustrates insula responses descriptively. Figures 4B and 6B show conditional brain–behavior associations in selected clusters. The median splits in Supplemental Figures 4 and 5 are for visualization only. Figure 5B shows raw observations and an unadjusted line. The corresponding brain–behavior models adjust for age, gender, mean framewise displacement and temporal signal-to-noise ratio.

Updated axis labels, facet headings and the restored plotting area in Figure 5B affect presentation only.
