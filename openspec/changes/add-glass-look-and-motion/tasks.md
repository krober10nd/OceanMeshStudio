# Tasks

One commit per part.

## 0. Agreement
- [x] 0.1 Keith's answers (in `proposal.md`)

## A. One set of colours and shapes
- [x] A.1 Named variables for surfaces, text, lines, states, corners, shadows and timings
- [x] A.2 Replace the colours in the stylesheet, the page's inline styles and the interface parts written by the script; leave the map's,
      charts' and markers' colours
- [x] A.3 Pictures of 14 states before and after: the same to the eye (near-equal greys were joined: 94 colours became 38)

## B. Glass and a quieter page
- [x] B.1 `data-look` on `<html>` (set before the first drawing by part E)
- [x] B.2 Glass on the floating boxes listed in `design.md`, solid as the fallback
- [x] B.3 Darker secondary, error and warning text on glass; opaque backing for colour bars and charts
- [x] B.4 Task bar, side panels, sections, buttons and fields: fewer lines, one corner scale, a visible keyboard focus
- [x] B.5 Check that the File menu opens whole and that every box can be read over the basemaps, a dark fill and a white one

## C. Windows that move
- [x] C.1 Centre `.mbox` and `#empty` with `translate` instead of `transform`
- [x] C.2 Opening and closing of dialogs, menus, the shortcuts panel, the element box, the elevation model window, the shape card and
      messages, in styles only
- [x] C.3 Dialogs grow from the last press outside a dialog, or from the middle when opened by a key
- [x] C.4 A box that is closing takes no clicks

## D. Clicks that answer
- [x] D.1 Press and release of buttons
- [x] D.2 Sliding highlight for the stage tabs and *Fill*
- [x] D.3 Stage panels slide in from their side; contents of a section fade in (heights are not animated)

## E. A choice, tests and guide
- [x] E.1 *File > Look and motion...*, kept in the browser, with the computer's settings followed
- [x] E.2 Solid from the start where the map is drawn without a graphics processor
- [x] E.3 `harness.js`: reduced motion; `look_motion.js`: the scenarios of the spec with motion on, no page errors
- [x] E.4 Whole test suite (535 passed); time of a pan step on 157,000 nodes: glass 288 ms, solid 283 ms
- [ ] E.5 Try by hand in Safari and Firefox (Keith's Mac), and in Edge on Windows
- [x] E.6 Guide: a paragraph in section 2
- [x] E.7a Picture tools ask for glass
- [ ] E.7b Retake the pictures of the guide and the README (Keith's computer: GSHHS and SRTM15+)
- [ ] E.8 Archive: fold the delta into `specs/viewer/spec.md`
