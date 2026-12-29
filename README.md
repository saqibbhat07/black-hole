# Black Hole

A C++17 simulation of what a black hole surrounded by glowing gas would look like.
It follows millions of light rays along their curved paths, using only the standard
library.

![A black hole with a bright, warped disc of gas](images/black-hole.jpg)

![The view as the camera swings above the disc](images/orbit.gif)

The same scene around a black hole spinning at 95% of the limit:

![A spinning black hole with a lopsided shadow](images/spinning.jpg)

Spin drags space around with it. The shadow becomes lopsided, flattened on the side
turning towards you, and gas can orbit much closer in, where it is hotter and faster.

Seen from the side, the disc is a glowing band. Gravity still shows its far side, above
and below the shadow at once:

![The disc seen edge-on](images/edge-on.jpg)

## What you are seeing

- **The arch over the top** is the far side of the disc. It is behind the black hole,
  but gravity bends its light up and over.
- **The dark circle** is the shadow, where light has fallen in. Without spin, it looks
  about 2.6 times wider than the black hole itself, because gravity bends light inwards.
- **The thin ring** at its edge is light that circled the black hole before escaping.
- **The bright left side** is gas moving towards you. Without spin, it reaches half
  the speed of light. The Doppler effect makes it brighter and bluer.
- **The stretched stars** are ordinary points of light, smeared by the bending.

## Build and run

```bash
cmake -S . -B build
cmake --build build
ctest --test-dir build
./build/blackhole black-hole.png
./build/blackhole spinning.png --preset spinning
```

Some options to try, all listed by running it with no arguments:

| Option | Meaning |
|---|---|
| `--preset spinning` | A ready-made look: `classic` or `spinning`. Other options override it |
| `--spin 0.95` | How fast the hole spins. Negative means against the gas |
| `--thickness 0` | Depth of the disc as a share of its radius. 0 is flat and renders twice as fast |
| `--tilt 60` | Degrees the camera sits above the disc |
| `--heat 9000` | Temperature of the hottest gas, in kelvin |
| `--width 640 --height 360 --samples 1` | A quick, rough preview |

To make the animation, you also need [FFmpeg](https://ffmpeg.org):

```bash
mkdir -p frames
./build/blackhole frames --frames 72 --width 640 --height 360 --samples 2
ffmpeg -framerate 18 -i frames/%04d.png -vf "scale=560:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=96[p];[b][p]paletteuse=dither=bayer:bayer_scale=4" orbit.gif
```

## How it works

Rays are traced backwards, from the camera into the scene. Each one follows the exact
path that general relativity gives for light around a spinning black hole, known as
the Kerr metric. The program solves Hamilton's equations for each ray in Kerr-Schild
coordinates, which stay well behaved at the horizon.

Each step's length adapts to its estimated error, so rays take long steps where space is
nearly flat and short ones near the hole. Every CPU core follows eight rays at a time.
On an Apple M2 this traces about 0.5 million rays per second, or 1.3 million with a flat
disc. `./build/benchmark` measures it on your computer.

Inside the disc, light is added up piece by piece along each ray, and gas in front dims
what is behind it. At each point, the program works out how hot the gas is and how much
its light has shifted in frequency, which sets the colour and brightness. The
temperature at each distance follows the relativistic formula of Page and Thorne (1974).

## What the tests check

- Light falls in when aimed closer than the exact limit, with and without spin, and
  for light going both with and against the spin.
- Energy, angular momentum and Carter's constant stay the same along each path.
- The closest stable orbit matches published values at four spins.
- The heat from the disc matches the energy and angular momentum lost by the gas, added
  up separately at five spins, and approaches Newton's formula far away.
- Halving the size of the pieces inside the disc makes no visible difference, and the
  amount of gas does not depend on how thickly it is spread.
- Light passing far away bends by the angle Einstein's theory predicts.
- Without spin, light can circle at 1.5 times the horizon's radius, and the shadow has
  the right size when seen from three distances.
- Without spin, frequency shifts match the exact Doppler and gravity formulas.

## What is real and what is artistic

The light paths, shadow, frequency shifts and shape of the temperature profile are
physics. The gas streaks, stars and purple haze are made up. The gas temperature was
chosen for its colour, and the glow and stronger colours are added at the end, like
editing a photo.

The disc's depth is a chosen shape, not worked out from the pressure of the gas. Gas above
and below the middle is given the same temperature and orbit as the gas in the middle, and
denser streaks are made to glow more.
