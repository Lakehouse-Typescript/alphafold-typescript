import {
  computePLDDT,
  computePredictedAlignedError,
  predictedTmScore,
  summarizePLDDT,
} from "alphafold-typescript";

const scores = computePLDDT([
  [0, 0],
  [-500, 500],
]);
console.log(summarizePLDDT(scores).mean);

const logits = [
  [
    [2, 0, -1],
    [0, 0, 0],
  ],
  [
    [0, 1, 1],
    [2, 0, -1],
  ],
];
const breaks = [0, 1];
const { predictedAlignedError } = computePredictedAlignedError(logits, breaks);
console.log(predictedAlignedError, predictedTmScore(logits, breaks));
