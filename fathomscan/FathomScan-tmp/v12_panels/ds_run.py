import sys
from DeepSlice import DSModel
d = sys.argv[1]
m = DSModel("mouse")
m.predict(d + "/img/", ensemble=True, section_numbers=True)
m.save_predictions(d + "/raw")
m.propagate_angles()
m.enforce_index_spacing()
m.save_predictions(d + "/series")
print(m.predictions[["Filenames", "nr", "ox", "oy", "oz"]].head(3) if "nr" in m.predictions else m.predictions.columns.tolist())
