# Change: A quieter look with glass and gentle motion

Status: proposed 2026-12-23, waiting for Keith's agreement. Nothing is built. Branch `glass-look`, from `dev-v1.8`.

## Why
Keith asked for "a minimalist theme and subtle animations to the windows and clicks", inspired by Liquid Glass on the iPhone and Mac, with
animations "reminiscent of the original iPhone but modern and non invasive".

Today boxes appear and vanish in one frame, corners and shadows differ from box to box, and the stylesheet names 94 different colours. The
floating boxes are nearly opaque, so the mesh under them is lost, or shows through sharp enough to disturb the text.

## What changes
- **A. One set of colours and shapes.** Colours, corners, shadows and timings move into named variables. No visible change.
- **B. Glass and a quieter page.** Boxes that float over the map become frosted glass: tinted, blurred, with a bright rim, a soft shadow and
  round corners. The task bar and the side panels stay where they are, plain and opaque, with fewer lines and greys. Scientific colours
  (colour bars, charts, markers, the map) do not change.
- **C. Windows that move.** Dialogs grow from the button that opened them and settle with a slight spring; menus unfold from their button;
  messages rise into place. Closing is shorter and has no spring.
- **D. Clicks that answer.** Buttons give under the pointer and spring back; the highlight slides between *Build mesh* and *Improve mesh*
  and between the choices of *Fill*; the panel of a stage slides in from its side, as pages did on the first iPhone.
- **E. A choice.** *File > Look and motion...*: glass or solid, motion on or off. The computer's own settings for less motion, less
  transparency and more contrast are followed. Computers that draw without a graphics processor start with solid.

## What does not change
- What the tools do, where they are, their names and shortcuts, and every server route.
- The map: panning, zooming and drawing get no added motion, so a click always lands where the pointer is.
- Dependencies: styles and a little JavaScript in `gui/index.html`; no library, font or picture is added.

## Not included
- Side panels floating as glass over a map as wide as the window. The map would need to know which part of it is covered (fit, step
  focus, labels, legends): a change of its own.
- Bending of light at the edges of the glass. Only Chrome and Edge can do it in a page; a bright rim stands in for it.
- A dark look. The variables of part A make it possible later.
- The browser's own questions ("Clear the mesh?", about 20 places). A page cannot style them; replacing them is a change of its own.
- Sounds, bouncing scrolling, and motion that repeats.

## Impact
- Specs: `viewer` (six requirements added, none modified).
- Code: `gui/index.html` (styles; a small script for the settings; about 40 inline colours). The code that opens and closes boxes stays as it is.
- Tests: `tests/browser/harness.js` asks for reduced motion, so the present scripts run as before; new `tests/browser/look_motion.js`.
- Guide and front page: every picture of the viewer is out of date and must be retaken, on a computer with the example's data.
- Overlap with `work-in-tiles`: none in code; both change the guide.

## To decide
1. Glass for everyone from the start (proposed), or solid from the start and glass by choice?
2. Side panels docked and plain (proposed), or wait for a map as wide as the window?
3. Released with `work-in-tiles`, or after it?
