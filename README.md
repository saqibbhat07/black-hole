# Black Hole

A C++17 simulation of what a black hole surrounded by glowing gas would look like.
It follows millions of light rays along their curved paths, using only the standard
library.

![A black hole with a bright, warped disc of gas](images/black-hole.jpg)

![The view as the camera swings above the disc](images/orbit.gif)

## What you are seeing

- **The arch over the top** is the far side of the disc. It is behind the black hole,
  but gravity bends its light up and over.
- **The dark circle** is the shadow, where light has fallen in. It looks about 2.6
  times wider than the black hole itself, because gravity bends light inwards.
- **The thin ring** at its edge is light that circled the black hole before escaping.
- **The bright left side** is gas moving towards you at up to half the speed of light.
  The Doppler effect makes it brighter and bluer.
- **The stretched stars** are ordinary points of light, smeared by the bending.

## Build and run

```bash
cmake -S . -B build
cmake --build build
ctest --test-dir build
./build/blackhole still black-hole.png 8
```

The last number is how many degrees the camera sits above the disc. Try 2 or 60.

To make the animation, you also need [FFmpeg](https://ffmpeg.org):

```bash
mkdir -p frames
./build/blackhole frames frames 72
ffmpeg -framerate 18 -i frames/%04d.png -vf "scale=560:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=96[p];[b][p]paletteuse=dither=bayer:bayer_scale=4" orbit.gif
```

## How it works

Rays are traced backwards, from the camera into the scene. Each one follows the exact
path that general relativity gives for light around a black hole that does not spin.
Where a ray crosses the disc, the program works out how hot the gas is and how much
its light has shifted in frequency, which sets the colour and brightness.

## What the tests check

- Light aimed closer than 3√3 times the black hole's mass falls in.
- Light passing far away bends by the angle Einstein's theory predicts.
- Light can circle at the photon sphere, 1.5 times the horizon's radius.
- The shadow has the right size when seen from three distances.
- Frequency shifts match the exact Doppler and gravity formulas.

## What is real and what is artistic

The light paths, shadow, frequency shifts and shape of the temperature profile are
physics. The gas streaks, stars and purple haze are made up. The gas temperature was
chosen for its colour, and the glow and stronger colours are added at the end, like
editing a photo.

The black hole does not spin, although real ones do. The gas is also treated as
perfectly flat.
