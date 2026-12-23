# Tasks

One commit per part. Nothing starts before Keith's agreement.

## 0. Agreement
- [ ] 0.1 Keith answers the three questions in `proposal.md`

## A. One set of colours and shapes
- [ ] A.1 Named variables for surfaces, text, lines, states, corners, shadows and timings
- [ ] A.2 Replace the colours in the stylesheet, the page's inline styles and the interface parts written by the script; leave the map's,
      charts' and markers' colours
- [ ] A.3 Pictures of both stages, a dialog and the File menu before and after: the same

## B. Glass and a quieter page
- [ ] B.1 `data-look` and `data-motion` on `<html>`, set before the first drawing
- [ ] B.2 Glass on the floating boxes listed in `design.md`, solid as the fallback
- [ ] B.3 Darker secondary, error and warning text on glass; opaque backing for colour bars and charts
- [ ] B.4 Task bar, side panels, sections, buttons and fields: fewer lines, one corner scale, a visible keyboard focus
- [ ] B.5 Check that the File menu opens whole and that every box can be read over the basemaps, a dark fill and a white one

## C. Windows that move
- [ ] C.1 Centre `.mbox` and `#empty` with `translate` instead of `transform`
- [ ] C.2 Opening and closing of dialogs, menus, the shortcuts panel, the element box, the elevation model window, the shape card and
      messages, in styles only
- [ ] C.3 Dialogs grow from the last press outside a dialog, or from the middle when opened by a key
- [ ] C.4 A box that is closing takes no clicks

## D. Clicks that answer
- [ ] D.1 Press and release of buttons
- [ ] D.2 Sliding highlight for the stage tabs and *Fill*
- [ ] D.3 Stage panels slide in from their side; contents of a section fade in (heights are not animated)

## E. A choice, tests and guide
- [ ] E.1 *File > Look and motion...*, kept in the browser, with the computer's settings followed
- [ ] E.2 Solid from the start where the map is drawn without a graphics processor
- [ ] E.3 `harness.js`: reduced motion; `look_motion.js`: the scenarios of the spec with motion on, no page errors
- [ ] E.4 Whole test suite; time of a pan step on 150,000 nodes, glass against solid
- [ ] E.5 Try by hand in Safari and Firefox (Keith's Mac), and in Edge on Windows
- [ ] E.6 Guide: a paragraph in section 2
- [ ] E.7 Picture tools ask for glass; retake the pictures of the guide and the README (Keith's computer: GSHHS and SRTM15+)
- [ ] E.8 Archive: fold the delta into `specs/viewer/spec.md`
