## ADDED Requirements

### Requirement: Look
The system SHALL draw the interface in one look: a plain, opaque task bar and side panels, and boxes over the map as frosted glass (tinted,
blurred, with a bright rim, a soft shadow and round corners). The *INVALID* banner, error messages, the Stop box and the status strip SHALL stay
opaque. Colour bars and charts SHALL have an opaque backing, and the colours of the map, markers, legends and boundary types SHALL NOT be changed
by the look. Browsers without backdrop blur SHALL show the boxes solid.

#### Scenario: A box over the mesh
- **WHEN** the look is glass and the mesh quality box lies over a mesh shaded by quality
- **THEN** the box has a backdrop blur, and the mesh behind it shows as soft colour without edges or markers that can be made out

#### Scenario: Legend colours
- **WHEN** the look is changed between glass and solid
- **THEN** the pixels of the colour bar are the same

#### Scenario: File menu
- **WHEN** *File* is pressed in either look
- **THEN** the whole menu shows below its button and every entry can be clicked

### Requirement: Text on glass
Text on glass SHALL have a contrast of at least 4.5 to 1 whatever is behind the box, black included. Buttons and fields reached with the Tab key
SHALL show a visible outline.

#### Scenario: Dark fill
- **WHEN** the mesh quality box lies over black
- **THEN** its main, secondary, error, warning and good text each have a contrast of 4.5 to 1 or more

### Requirement: Windows in motion
Dialogs SHALL grow from the place of the press that opened them (from the middle when opened by a key) and settle in 340 ms or less with a slight
spring; menus SHALL unfold from their button; messages SHALL rise into place. Closing SHALL take 180 ms or less, without a spring. A box that is
open and gets new contents SHALL NOT play its opening again. Browsers that cannot animate opening SHALL show and hide boxes at once.

#### Scenario: Dialog from the menu
- **WHEN** *Processor cores...* is chosen under *File* with motion on
- **THEN** the dialog grows from that entry, stays centred in the window when it comes to rest, and is at full size within 400 ms

#### Scenario: Another element
- **WHEN** the element box is open and another element is clicked
- **THEN** the contents change with no motion

### Requirement: Presses in motion
A pressed button SHALL give way at once and spring back when released. The highlight SHALL slide between the stages and between the choices of
*Fill*. The panel of a stage SHALL slide in from its side, and the contents of a section SHALL fade in. A click anywhere on a button SHALL count,
its edges included.

#### Scenario: Press at the edge
- **WHEN** a button is pressed 2 pixels inside its left edge, held for 120 ms and released
- **THEN** the button acts once

#### Scenario: Build step to the top
- **WHEN** a Build step opens with motion on
- **THEN** it stands at the top of the right panel, as far as the panel scrolls

### Requirement: Motion never in the way
Motion SHALL NOT delay an action, a shortcut or a click, and SHALL NOT be added to the map, its labels or the inspect read-out. A box that is
closing SHALL count as closed at once: it takes no clicks, and shortcuts act as if it were gone. Nothing SHALL be animated while nothing happens;
progress indicators of running work are the exception.

#### Scenario: Click while a dialog fades
- **WHEN** the file browser is closed with Esc and the map is clicked 40 ms later
- **THEN** the map takes the click

#### Scenario: At rest
- **WHEN** no work is running and one second has passed since the last press
- **THEN** no animation is running in the page

### Requirement: Choice of look and motion
*File > Look and motion...* SHALL offer the look (glass, solid) and motion (as the computer is set, on, off), apply a choice at once and keep it for
later sessions in the same browser. By default the system SHALL follow the computer's settings: with less motion, boxes only fade, for 100 ms or
less; with less transparency or more contrast, boxes are solid. Until a look is chosen, a computer that draws the map without a graphics processor
SHALL start with solid.

#### Scenario: Kept
- **WHEN** solid and motion off are chosen and the page is reloaded
- **THEN** the page opens solid with motion off, with no glass shown first

#### Scenario: Less motion on the computer
- **WHEN** the computer asks for less motion and nothing has been chosen in the viewer
- **THEN** a dialog opens with no change of size or place

#### Scenario: No graphics processor
- **WHEN** the viewer first opens in a browser that draws in software
- **THEN** the look is solid, and glass can be chosen
