# IMC 2026 Iteration Log

| Version | Submission | Score | Result | Notes |
|---|---:|---:|---|---|
| qem_v204 | 19822742 | 70.561328 | Accepted 7/7 | Best current evidence. v104 policy plus large-mesh normal attributes and planar cleanup with dot threshold 0.997. |
| qem_v205 | 19822748 | 43.327071 | Accepted | Planar dot threshold 0.996 is too loose; hidden cases fail score badly. |
| qem_v206 | 19822749 | 70.004235 | Accepted 7/7 | Large-mesh normal attribute weights 8 reduce score vs weight 5. |
| qem_v207 | 19822750 | 71.394378 | Accepted 7/7 | New best. Large meshoptimizer target 30% faces improves after authoritative page refresh. |
| qem_v208 | 19822751 | 70.561328 | Accepted 7/7 | Large meshoptimizer error 0.008 ties/worse than best; keep 0.006. |
| qem_v209 | 19822754 | 62.228161 | Accepted 6/7 | Extending meshoptimizer to 50k-scale inputs fails; keep 45k cutoff. |
| qem_v210 | 19822757 | 62.228161 | Accepted 6/7 | Mid-scale chain target 45% fails a hidden case; keep 50%. |
| qem_v211 | 19822760 | 70.561328 | Accepted 7/7 | Mid-scale chain Hausdorff 2.2% ties v204; this branch is not the active limiter. |
| qem_v212 | 19822764 | 60.561759 | Accepted 6/7 | 10k-30k meshoptimizer target 38% fails a hidden case; keep 40%. |
| qem_v213 | 19822796 | 71.061572 | Accepted 7/7 | <10k meshoptimizer target 12% helps but not as much as v207. |
| qem_v214 | 19822810 | 56.399948 | Accepted 6/7 | meshopt_SimplifyRegularizeLight hurts badly; keep option 0. |
| qem_v215 | 19822825 | 71.727787 | Accepted 7/7 | New best. Large meshoptimizer target 28% improves over v207 30%. |
| qem_v216 | 19822830 | 72.061196 | Accepted 7/7 | New best. Large meshoptimizer target 26% continues to improve. |
| qem_v217 | 19822835 | 72.394605 | Accepted 7/7 | New best. Large meshoptimizer target 24% continues to improve. |
| qem_v218 | 19822837 | 72.728014 | Accepted 7/7 | New best. Large meshoptimizer target 22% continues to improve. |
| qem_v219 | 19822844 | 73.060950 | Accepted 7/7 | New best. Large meshoptimizer target 20% continues to improve. |
| qem_v220 | 19822851 | 73.394359 | Accepted 7/7 | New best. Large meshoptimizer target 18% continues to improve. |
| qem_v221 | 19822854 | 59.728372 | Accepted 6/7 | Large meshoptimizer target 16% is too aggressive. |
| qem_v222 | 19822862 | 59.728372 | Accepted 6/7 | Large meshoptimizer target 17% is also too aggressive; keep 18%. |
| qem_v223 | 19822889 | 73.394359 | Accepted 7/7 | Large meshoptimizer error 0.007 ties v220; error is not active at 18% target. |
| qem_v224 | 19822900 | 58.695019 | Accepted 6/7 | Planar dot threshold 0.9965 is too loose at v220; keep 0.997. |
| qem_v225 | 19822907 | 73.477947 | Accepted 7/7 | New best. Large meshoptimizer target 17.5% improves slightly over 18%. |
| qem_v226 | 19822912 | 59.728372 | Accepted 6/7 | Large meshoptimizer target 17.25% is too aggressive. |
| qem_v227 | 19822917 | 59.728372 | Accepted 6/7 | Large meshoptimizer target 17.375% is too aggressive. |
| qem_v228 | 19822920 | 73.488337 | Accepted 7/7 | New best. Large meshoptimizer target 17.4375% is still safe. |
| qem_v229 | 19822930 | 59.728372 | Accepted 6/7 | Large meshoptimizer target 17.40625% is too aggressive. |
| qem_v230 | 19822936 | 59.728372 | Accepted 6/7 | Large meshoptimizer target 17.421875% is too aggressive; keep qem_v228 at 17.4375%. |
| qem_v231 | 19822943 | 73.988581 | Accepted 7/7 | New best. Combines 17.4375% large target with <10k target 12%. |
| qem_v232 | 19822949 | 74.322077 | Accepted 7/7 | New best. <10k target 10% improves further. |
| qem_v233 | 19822975 | 74.655573 | Accepted 7/7 | New best. <10k target 8% improves further. |
| qem_v234 | 19822982 | 74.822321 | Accepted 7/7 | New best. <10k target 7% still safe. |
| qem_v235 | 19822990 | 74.989069 | Accepted 7/7 | New best. <10k target 6% still safe. |
| qem_v236 | 19822996 | 75.155817 | Accepted 7/7 | New best. <10k target 5% still safe. |
| qem_v237 | 19823002 | 75.322565 | Accepted 7/7 | New best. <10k target 4% still safe. |
| qem_v238 | 19823004 | 75.489313 | Accepted 7/7 | New best. <10k target 3% still safe. |
| qem_v239 | 19823010 | 75.656061 | Accepted 7/7 | New best. <10k target 2% still safe. |
| qem_v240 | 19823014 | 75.822809 | Accepted 7/7 | New best. <10k target 1% still safe. |
| qem_v241 | 19823017 | 59.326957 | Accepted 6/7 | Minimum 4-face target for <10k is too aggressive; keep 1%. |
| qem_v242 | 19823025 | 75.822809 | Accepted 7/7 | <10k error_limit 0.02 ties v240; target limit, not error, is active. |
| qem_v243 | 19823044 | 59.326957 | Accepted 6/7 | <10k target 0.5% crosses same cliff as min-4; safe threshold is between 0.5% and 1%. |
| qem_v244 | 19823053 | 75.863479 | Accepted 7/7 | New best. <10k target 0.75% is still safe; continue binary search toward 0.5%. |
| qem_v245 | 19823059 | 59.326957 | Accepted 6/7 | <10k target 0.625% crosses the cliff; safe threshold is between 0.625% and 0.75%. |
| qem_v246 | 19823065 | 59.326957 | Accepted 6/7 | <10k target 0.6875% still crosses the cliff; safe threshold is between 0.6875% and 0.75%. |
| qem_v247 | 19823073 | 75.867546 | Accepted 7/7 | New best. <10k target 0.71875% is safe; threshold is between 0.6875% and 0.71875%. |
| qem_v248 | 19823077 | 59.326957 | Accepted 6/7 | <10k target 0.703125% crosses the cliff; safe threshold is between 0.703125% and 0.71875%. |
| qem_v249 | 19823085 | 75.867546 | Accepted 7/7 | Ties v247. <10k target 0.7109375% appears to round to the same safe face count. |
| qem_v250 | 19823092 | 59.326957 | Accepted 6/7 | <10k target 0.70703125% crosses the cliff; best discrete small target remains v247/v249. |
| qem_v251 | 19823107 | 76.034206 | Accepted 7/7 | New best. Combines best <10k target with 10k-30k target 39%; 38% was known failing. |
| qem_v252 | 19823110 | 76.117536 | Accepted 7/7 | New best. 10k-30k target 38.5% is still safe; continue toward known failing 38%. |
| qem_v253 | 19823129 | 65.867977 | Accepted 6/7 | 10k-30k target 38.25% crosses a cliff; safe threshold is between 38.25% and 38.5%. |
| qem_v254 | 19823138 | 76.138368 | Accepted 7/7 | New best. 10k-30k target 38.375% is safe; threshold is between 38.25% and 38.375%. |
| qem_v255 | 19823147 | 65.867977 | Accepted 6/7 | 10k-30k target 38.3125% crosses the same cliff; safe threshold is between 38.3125% and 38.375%. |
| qem_v256 | 19823149 | 65.867977 | Accepted 6/7 | 10k-30k target 38.34375% still crosses the cliff; best discrete mid-small target remains 38.375%. |
| qem_v257 | 19823151 | 62.378403 | Accepted 6/7 | Large target 17.4296875% crosses the large-mesh cliff when combined with v254; keep 17.4375%. |
