from delineator.core import trace_downstream
from matplotlib import pyplot as plt

lat, lng = 63.447, -19.219

path_gdf = trace_downstream(lat, lng)

path_gdf.plot()
plt.show()
