import nodeTest from 'node:test';
import { inTest } from './capture.js';

export * from 'node:test';

function wrap(register) {
  return (...args) => {
    const callback = args.at(-1);
    if (typeof callback === 'function') {
      args[args.length - 1] = (context) => inTest(context.name, () => {
        context.test = wrap(context.test.bind(context));
        return callback(context);
      });
    }
    return register(...args);
  };
}

export const test = Object.assign(wrap(nodeTest), {
  ...nodeTest,
  skip: wrap(nodeTest.skip),
  only: wrap(nodeTest.only),
  todo: wrap(nodeTest.todo),
});
export default test;
