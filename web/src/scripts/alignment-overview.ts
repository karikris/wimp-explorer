import type {MsaViewModel} from 'react-msaview';
import type {KeyboardEvent} from 'react';

export function overviewControls(model: MsaViewModel) {
  const label = 'Whole-protein overview';
  if (!model.showHorizontalScrollbar) return {role: 'img', 'aria-label': label};
  const first = Math.floor(-model.scrollX / model.colWidth) + 1;
  const last = Math.min(model.numColumns, Math.ceil((model.msaCanvasWidth - model.scrollX) / model.colWidth));
  const maximum = Math.floor(-model.maxScrollX / model.colWidth) + 1;
  return {
    role: 'slider', tabIndex: 0, 'aria-label': label, 'aria-valuemin': 1, 'aria-valuemax': maximum,
    'aria-valuenow': Math.min(first, maximum), 'aria-valuetext': `Columns ${first}–${last} of ${model.numColumns}`,
    onKeyDown(event: KeyboardEvent<HTMLCanvasElement>) {
      const step = model.colWidth, page = Math.max(step, model.msaCanvasWidth - step);
      const positions: Record<string, number> = {
        Home: 0, End: model.maxScrollX, ArrowLeft: model.scrollX + step, ArrowRight: model.scrollX - step,
        PageUp: model.scrollX + page, PageDown: model.scrollX - page,
      };
      if (Object.hasOwn(positions, event.key)) {
        event.preventDefault();
        model.setScrollX(Math.max(model.maxScrollX, Math.min(0, positions[event.key])));
      }
    },
  };
}
