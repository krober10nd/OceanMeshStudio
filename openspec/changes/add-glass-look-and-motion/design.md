# Design: a quieter look with glass and gentle motion

Everything marked *measured* was tried before building, on the viewer of version 1.7 with a trial stylesheet, in Chrome 159 on Linux with 2 cores and
no graphics processor. The trial is not in the repository.

## Principles
1. **Glass only for what floats over the map.** Apple's own guidance is to keep the material for controls above the content and out of the
   content itself (Human Interface Guidelines, Materials). The side panels hold text and numbers beside the map, not over it; they stay plain.
2. **The map is the instrument.** Nothing added moves, tints or delays it. Colour bars and charts keep opaque backing, so a colour on a legend
   is the colour on the mesh.
3. **Motion explains or answers.** It shows where a window came from or that a press was taken. Nothing loops, nothing is waited for.

## A. Variables
Surfaces (`--page`, `--panel`, `--glass`, `--field`), text (`--ink`, `--muted`, `--accent`, `--err`, `--warn`, `--ok`), `--line`, corners (8, 12 and
16 px: controls, small boxes, windows), `--rim`, `--lift` (shadows) and timings. The stylesheet has 192 colour values, 94 different; those of the
interface go through variables. Near-equal greys were joined: 38 are left. Colours of the map, markers, charts and boundary types are data and stay where they are.

## B. Glass
- `background: rgba(250,250,252,.86)`; `backdrop-filter: blur(18px) saturate(1.6)` (also with `-webkit-`); a bright line inside the edge; one soft
  shadow. Where the filter is missing the box is solid.
- **Which boxes:** mesh quality, element box, issue legend, colour legend, size legend, elevation model window, shape card, inspect read-out, File
  menu, shortcuts, dialogs, start dialog. Not glass: the red *INVALID* banner, error messages, the Stop box and the status strip, which must stand out.
- **No glass inside glass**: fields and rows inside a glass box are plain.
- **Reading on it.** Worst case, black behind the box, against 4.5 to 1 (computed):

  | text | on glass | contrast | today's colour there |
  |---|---|---|---|
  | main | `#1d1d1b` | 11.8 | same |
  | secondary | `#55544f` | 5.3 | `#6b6a65`: 3.8 |
  | error | `#a1251b` | 5.2 | `#b3261e`: 4.6 |
  | warning | `#7a5000` | 4.9 | `#b26a00`: 3.0 |
  | good | `#176b30` | 4.6 | `#1a7f37`: 3.5 |

- **Trap (measured):** a `backdrop-filter` on `#top` makes the bar the frame of reference for the File menu inside it, and the bar's `overflow: hidden`
  then cuts the menu off: it does not show. The bar stays opaque. The same holds for `transform` or `filter` on any parent of `.menu` or `.modal`.
- **Cost (measured):** time of one pan step, middle of 5 runs in alternating order. The spread between runs is about as large as the differences.

  | nodes | today | glass, no blur | glass |
  |---|---|---|---|
  | 3,139 | 75 ms | 73 ms | 75 ms |
  | 157,487 | 258 ms | 263 ms | 297 ms |

  This is the slow case, drawing on the processor. It has not been measured with a graphics processor.
  As built, 7 runs each on 157,487 nodes: glass 288 ms, solid 283 ms, runs from 264 to 299 ms: no difference that can be told from the spread.

## C. Opening and closing, in styles only
Boxes are opened and closed by setting `style.display` (or the class `open` on menus), and the page, its shortcuts and the tests read that value back
as "is it open". That must stay true at once, so no closing timers are added. Instead:

```css
.modal { transition:background-color .18s, display .18s allow-discrete; }
.modal[style*="none"] .mbox { opacity:0; scale:.92; }
@starting-style { .modal .mbox { opacity:0; scale:.92; } }
```

- The styles name the closed state (`style*="none"`), so a box that is shown in any other way is simply there.
- The shade behind a dialog fades by its colour, not by `opacity`: an opacity on the parent would keep the blur from the glass until the end.

- The File menu is now kept inside the window by its real width; it ran 64 px over the right edge of a 1500 px window.
- *Measured:* after closing, `style.display` reads "none" in the same instant while the box fades for its 0.2 s; a click during the fade went to the
  map (3 of 3). `pointer-events: none` is set on closing boxes as well, so as not to rely on it.
- **Browsers:** Chrome and Edge 117, Firefox 129, Safari 17.5 (web.dev, "Now in Baseline: animating entry effects"). Older ones open and close at
  once, as today.
- **Where it grows from.** A `pointerdown` listener keeps the place of the last press outside a dialog in `--px`, `--py`; a key press puts them back in
  the middle. `transform-origin: calc(50% + var(--px) - 50vw) calc(50% + var(--py) - 50vh)` does the rest.
- **Trap (measured):** `scale` on a box centred with `transform: translate(-50%,-50%)` moves it 22 px off centre at 0.92. Centred with
  `translate: -50% -50%` it stays. Boxes that keep `transform` (shape card, messages) rise with `translate` and are not scaled. The Stop box and the drawing hint come and go often: they only fade.
- Labels of the latitude and longitude lines keep clear of the legends by measuring them (`gratBoxes`), so the legends and the mesh quality box are
  not scaled.
- A box that is already open and gets new contents (another element, another message) does not play again: its `display` has not changed.

## D. Presses, tabs and panels
- Buttons go to 0.96 of their size in 60 ms and spring back in 280 ms.
- **Trap (measured):** a button that shrinks under the pointer loses clicks within a few pixels of its edge: the release lands outside. 0 of 4 such
  clicks arrived on a 250 px button; with an invisible border (`::after`, 3% and 1 px all round) 4 of 4 did. Buttons that touch each other, 24 px and
  smaller, or in lists are darkened instead of shrunk.
- The sliding highlight is a `::before` behind the buttons, placed by `slidingPill()`, which watches the buttons' classes and sizes.
- Stage panels come 24 px from their own side (Build from the left, Improve from the right) while fading in. The panel that leaves is gone at once:
  two panels at a time would double the scroll height. `#right` hides sideways overflow for that moment only, so that no scroll bar shows.
- **Heights are not animated.** `stepToTop` measures where a step is in the frame after it opens; a section still growing would scroll to the wrong
  place. Its contents fade in and drop 6 px instead.

## Timings
| what | opens | closes |
|---|---|---|
| dialog, shortcuts | 340 ms, spring (4.5% over) | 180 ms, no spring |
| menu | 260 ms, spring | 140 ms |
| element box, elevation models, shape card, message | 240 ms | 160 ms |
| button | 60 ms down | 280 ms back, spring |
| tab highlight, stage panel, section contents | 220 ms | at once |

The spring is one `linear()` curve in a variable; browsers without it use an ease-out. Only `opacity`, `scale` and `translate` move, which need no new
layout (and the width of the sliding highlight, which nothing else depends on). Not animated: the inspect read-out (it follows the pointer), legends, numbers, lists, progress (as today) and everything on the map.

## E. The choice
- `<html data-look="glass|solid" data-motion="on|off">`, set by a few lines in the head so that nothing flashes. Kept in `localStorage`, guarded, as
  the other view choices are.
- **Look:** glass, solid. Solid has the same shapes and colours with opaque boxes. Today's look is not kept as a third.
- **Motion:** as the computer is set, on, off. With `prefers-reduced-motion` boxes only fade, for 100 ms or less; *on* overrides it.
- `prefers-reduced-transparency`, `prefers-contrast: more` and `forced-colors` give solid boxes with clear outlines.
- When WebGL reports a software renderer (SwiftShader, llvmpipe, Microsoft Basic Render) and nothing has been chosen, the look starts solid.

## Tests
- The harness asks for reduced motion; Playwright waits for things to stop moving before it clicks, and the 42 scripts would otherwise slow down.
- Headless Chrome draws in software, so it starts solid; `look_motion.js` and the picture tools choose glass themselves.
- `look_motion.js` checks states and rectangles, not pictures or timings that depend on the computer.
