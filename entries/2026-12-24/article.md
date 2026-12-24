In Ipseity Daily, people who said “Yes” to *student* tended to be younger than people who said “Yes” to *homeowner*. The average age was 34.4 years for student endorsers and 46.2 years for homeowner endorsers. The two age distributions still overlapped. Putting them on the same chart shows where they differed most and how much the answer depends on which ages you compare.

## Whose ages went into the comparison

Ipseity Daily asks American adults whether words or phrases describe them on the day they take the survey. This analysis uses its CC BY 4.0 snapshot of 848,845 signifier answers from July 8, 2025, through December 23, 2026. The two groups come from Yes answers to the survey items *student* and *homeowner*. In particular, student endorsement is a response to the self-description question. Signifiers are assigned in sets, and people can skip items, so each group was built from recorded Yes answers to its own item.

There were 1,167 student Yes answers and 5,327 homeowner Yes answers. Age was missing from 1 student Yes and 3 homeowner Yes answers. Together, the two items supplied 6,490 Yes answers with an age, spanning 6,132 respondent-days and 3,404 distinct respondents. A respondent-day counts a person once on a survey date, even if they answered both items that day.

Some people took the survey repeatedly. To give each person the same weight within a group, I kept their first Yes answer with a recorded age for that item. That yielded 904 student endorsers and 2,785 homeowner endorsers. Among them, 285 contributed to both groups, each with an age from the date of their first eligible Yes for that item.

## Reading the two age distributions

The chart uses cumulative shares. Pick an age on the horizontal axis and read up to either line. Its height tells you what share of that group was that age or younger. The student line rises earlier, so it reaches the halfway mark at a younger age. The median was 32 for student endorsers and 45 for homeowner endorsers.

The middle half of student ages ran from 24 to 42 years, compared with 37 to 55 years among homeowner endorsers. Their standard deviations, which describe how spread out the ages are around each average, were similar at 12.7 and 12.4 years, respectively. The overlap in the middle ranges shows that knowing someone’s group gives only a rough guide to their age.

## Three ways to test for a difference

I used 9,999 bootstrap samples to estimate how much each comparison might vary. Each sample drew respondents with replacement from the combined group. When a person belonged to both groups, their ages traveled together whenever they were drawn. The tests use the variation in these resampled differences to judge how unusual the observed differences would be under their respective null hypotheses.

- **Compare the averages.** Homeowner endorsers were 11.8 years older on average, with a 95% confidence interval of 10.9 to 12.7 years. This test asks whether the two groups could have the same mean age.
- **Compare age ranks.** Draw a recorded age at random from each group and give ties half credit. The estimated chance that the homeowner age was higher was 75.6%, with a 95% confidence interval of 73.8% to 77.4%. This test uses the order of the ages and compares that chance with 50%.
- **Compare the full curves.** This test looks for the widest vertical separation anywhere on the chart. The observed gap was largest at age 32, where 51.7% of student endorsers and 12.8% of homeowner endorsers were that age or younger. The gap was 38.9 percentage points, with a 95% confidence interval of 34.6 to 43.2 points for the largest gap across ages.

All three comparisons yielded a p-value of 0.0003 after the Holm adjustment, which accounts for running several tests. That was the smallest adjusted value the resampling procedure could report with this many draws. The intervals show the size of the differences that the data support under the respondent resampling design.

## What the comparison covers

People who took the survey more often had more chances to endorse an item, even though each person counted once per group. Who was offered each item and when could also affect the age profiles. The curves pool ages recorded at endorsement across the full date range.

The results describe the adults who took part and endorsed these items. They show how age and self-description went together in this survey. Estimating the age distributions of all U.S. students or homeowners would require a sample designed to represent those populations.
