// The numerical references store complex indices as [n, k] pairs.
export const mediumOf = ([n, k]) => ({ n, k });

export const stackOf = (n0, ns, layers) => ({
    incident: mediumOf(n0),
    substrate: mediumOf(ns),
    layers: layers.map(({ n, d }) => ({ ...mediumOf(n), d })),
});
