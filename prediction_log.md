E1
Prediction: Both sharp and blurry reconstructions come back perfect. A is tall (864 x 256) with independent columns, so it is left-invertible (pinv(A)*A = I) and without noise x_hat = x.
Outcome: The prediction was partly right. The sharp error was 4.6e-12, but the blurry error was 4.6e-4, which is about 10^8 times larger. With no measurement noise, the potential error is rounding, and the nearly singular A'A of the blurry scanner potentially amplifies the error.

E2
Prediction: The error grows linearly with nu, so error/nu stays about the same for nu = 0.001, 0.01 and 0.05. The blurry amplification is about 10^7 times the sharp one, since the blurry error was about 10^8 times larger in E1.
Outcome: The prediction was partly right. The error grew linearly with nu, with error/nu between 63 and 67 for sharp beams, but the blurry amplification was only about 5x10^3 times the sharp one. E1 solves with A'A, which contains A twice and squares its sensitivity to the nearly identical blurry columns, while the noise error pinv(A)*v contains A once. So the E2 ratio is roughly the square root of the E1 ratio, sqrt(10^8) = 10^4, which matches the measured order.

E3
Prediction: As lambda grows the blur part grows and the noise part shrinks, so the total error is U-shaped, and the blurry scanner stays worse even at its best lambda. The residual rule picks a smaller lambda than the one with the lowest true error.
Outcome: The prediction was partly right. The error was U-shaped and the blurry scanner stayed worse (0.22 for sharp and 0.52 for blurry), but the residual rule picked exactly the best lambda in all three cases. A tall A has more equations than unknowns, so the reconstruction fits part of the noise and the residual stays slightly below ||v|| near the optimum. The rule keeps increasing lambda until the residual reaches ||v||, so it stops at or after the optimum.

E4
Prediction: As lambda grows the peak goes up and the spread goes down, because the penalty removes noisy ripples around the dot. The center pixel comes back best and the corner worst, because beams cross the center from all directions but reach the corner from only about a quarter of them.
Outcome: The prediction was partly right. The spread went down and the corner was worst, but the mid-edge pixel had the highest peak, and the peak went down (center 0.88 to 0.44). The penalty pushes every pixel toward zero, including the dot itself. The spread still fell because a larger lambda removed the faint streaks along the beam directions, leaving a compact but dimmer blob.

E5
Prediction: As lambda grows, CR and sigma_bg both go down. The lambda with the highest CNR is larger than the best-image lambda (10), because CNR can tolerate more blur in exchange for less noise.
Outcome: The prediction was mostly right. sigma_bg fell from 0.113 to 0.001 and CNR was highest at lambda = 1000, while the image was best at lambda = 10. CR stayed about 1.1 up to lambda = 10 and dropped to 0.56 only at lambda = 1000, because the r = 3 anomaly is wider than the PSF and mild smoothing only softens its edge.

E6
Prediction: CR depends on a, while sigma_bg and CNR do not. For an anomaly narrower than the PSF, CR is still high, higher for sharp than for blurry beams because blurry beams average and dim it. The blurry scanner finds smaller anomalies and the sharp scanner finds fainter ones.
Outcome: The prediction was partly right. Sharp CR was above blurry CR and the sharp scanner found the fainter anomaly. CR is independent of a, because R*delta doubles when a doubles, so CNR = a*CR/sigma_bg is the quantity proportional to a. A narrow anomaly loses CR (0.77 sharp and 0.17 blurry at r = 1), because it is spread over the PSF's area. For the same reason the sharp scanner also found the smaller anomaly (r = 1 versus r = 2), since a blurry beam averages a small anomaly with its neighbours.

E7
Prediction: In M2, the top of the recoverability map is dark and the middle is dimmer; in M3, the right side is dark and the left middle is dimmer. In M2, the dot near the top is nearly invisible and the dot near the bottom is visible, and CNR ranks near bottom > middle > near top.
Outcome: The prediction was right. CNR was 9.4 near the bottom, 6.9 in the middle and 3.3 near the top, because only nearly horizontal beams remain near the blocked side.

E8
Prediction: The error jumps sharply when |K| drops below n, because A_K becomes wide and hard to solve. At the same |K|, M1 is worse than M2, because random losses are spread everywhere and hard to isolate, while M2's loss is confined to one region.
Outcome: The prediction was wrong. The error rose smoothly (0.252 at |K| = 4608 and 0.277 at 3072), and at |K| = 3072 M2 was much worse than M1 (0.614 versus 0.268). With lambda = 1, A'A + lambda*I is invertible for any shape of A_K, so losing measurements costs accuracy gradually. Blocking the top removes every steep beam through one region, while random dropout keeps about half the beams through every region from every direction.
