//! Disjoint-set (`UnionFind`) and cluster partition (`Clusters`) data structures
//! matching GEOS 3.15.1 (`include/geos/operation/cluster/UnionFind.h`,
//! `src/operation/cluster/UnionFind.cpp`, `include/geos/operation/cluster/Clusters.h`,
//! and `src/operation/cluster/Clusters.cpp`).

/// Sentinel cluster ID indicating an element does not belong to any cluster
/// (matches `GEOS_CLUSTER_NONE` / `std::numeric_limits<std::size_t>::max()`).
pub const CLUSTER_NONE: usize = usize::MAX;

/// Disjoint-set (Union-Find) data structure for clustering indexed elements
/// (`geos::operation::cluster::UnionFind`).
#[derive(Debug, Clone)]
pub struct UnionFind {
    clusters: Vec<usize>,
    sizes: Vec<usize>,
    num_clusters: usize,
}

impl UnionFind {
    /// Creates a `UnionFind` structure for `n` elements (`0..n`), each initially in its
    /// own singleton cluster.
    pub fn new(n: usize) -> Self {
        Self {
            clusters: (0..n).collect(),
            sizes: vec![1; n],
            num_clusters: n,
        }
    }

    /// Returns the total number of elements managed by this structure.
    #[inline]
    pub fn len(&self) -> usize {
        self.clusters.len()
    }

    /// Returns `true` if there are zero elements.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.clusters.is_empty()
    }

    /// Returns `true` if elements `i` and `j` belong to the same cluster (`UnionFind::same`).
    #[inline]
    pub fn same(&mut self, i: usize, j: usize) -> bool {
        i == j || self.find(i) == self.find(j)
    }

    /// Returns `true` if elements `i` and `j` belong to different clusters
    /// (`UnionFind::different`).
    #[inline]
    pub fn different(&mut self, i: usize, j: usize) -> bool {
        !self.same(i, j)
    }

    /// Returns the representative root ID of the cluster containing `i`, performing full
    /// iterative path compression (`UnionFind::find`).
    pub fn find(&mut self, mut i: usize) -> usize {
        let mut root = i;
        while self.clusters[root] != root {
            root = self.clusters[root];
        }

        while i != root {
            let next = self.clusters[i];
            self.clusters[i] = root;
            i = next;
        }

        root
    }

    /// Merges the clusters containing elements `i` and `j` (`UnionFind::join`).
    ///
    /// Matches GEOS 3.15.1 root tie-breaking semantics so cluster representative IDs and
    /// resulting [`Clusters`] ordering are identical to C++ GEOS.
    pub fn join(&mut self, i: usize, j: usize) {
        let mut a = self.find(i);
        let mut b = self.find(j);

        if a == b {
            return;
        }

        if self.sizes[b] > self.sizes[a] || (self.sizes[a] == self.sizes[b] && b <= a) {
            std::mem::swap(&mut a, &mut b);
        }

        self.clusters[a] = self.clusters[b];
        self.sizes[b] += self.sizes[a];
        self.sizes[a] = 0;

        self.num_clusters -= 1;
    }

    /// Returns the current number of distinct clusters (`UnionFind::getNumClusters`).
    #[inline]
    pub const fn num_clusters(&self) -> usize {
        self.num_clusters
    }

    /// Sorts `elems` in place by their cluster representative root ID
    /// (`UnionFind::sortByCluster`).
    ///
    /// Uses a stable sort so elements within the same cluster retain their relative input
    /// order.
    pub fn sort_by_cluster(&mut self, elems: &mut [usize]) {
        for &e in elems.iter() {
            self.find(e);
        }
        let parents = &self.clusters;
        elems.sort_by_key(|&e| parents[e]);
    }

    /// Builds a [`Clusters`] view containing all elements `0..self.len()`
    /// (`UnionFind::getClusters()`).
    pub fn get_clusters(&mut self) -> Clusters {
        let elems: Vec<usize> = (0..self.clusters.len()).collect();
        let num_elems = self.clusters.len();
        Clusters::new(self, elems, num_elems)
    }

    /// Builds a [`Clusters`] view containing only the element indices in `elems`
    /// (`UnionFind::getClusters(std::vector<size_t>)`).
    pub fn get_clusters_for(&mut self, elems: Vec<usize>) -> Clusters {
        let num_elems = self.clusters.len();
        Clusters::new(self, elems, num_elems)
    }
}

/// Compact partition of element indices into numbered clusters
/// (`geos::operation::cluster::Clusters`).
///
/// Elements belonging to each cluster are stored contiguously in a single backing `Vec`
/// indexed by cluster start offsets.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Clusters {
    elems_in_cluster: Vec<usize>,
    starts: Vec<usize>,
    num_elems: usize,
}

impl Clusters {
    /// Constructs a `Clusters` partition from a [`UnionFind`], the subset of element
    /// indices included in clusters (`elems_in_cluster`), and the total number of input
    /// elements (`num_elems`).
    pub fn new(uf: &mut UnionFind, mut elems_in_cluster: Vec<usize>, num_elems: usize) -> Self {
        let mut starts = Vec::new();

        if !elems_in_cluster.is_empty() {
            uf.sort_by_cluster(&mut elems_in_cluster);

            starts.reserve(uf.num_clusters());
            starts.push(0);

            for i in 1..elems_in_cluster.len() {
                if uf.find(elems_in_cluster[i]) != uf.find(elems_in_cluster[i - 1]) {
                    starts.push(i);
                }
            }
        }

        Self {
            elems_in_cluster,
            starts,
            num_elems,
        }
    }

    /// Returns the number of clusters (`Clusters::getNumClusters`).
    #[inline]
    pub fn num_clusters(&self) -> usize {
        self.starts.len()
    }

    /// Returns `true` if no clusters were produced.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.starts.is_empty()
    }

    /// Returns the total number of input elements from which these clusters were generated.
    #[inline]
    pub const fn num_elems(&self) -> usize {
        self.num_elems
    }

    /// Returns the number of elements in `cluster` (`Clusters::getSize`).
    ///
    /// # Panics
    /// Panics if `cluster >= self.num_clusters()`.
    #[inline]
    pub fn cluster_size(&self, cluster: usize) -> usize {
        self.cluster_slice(cluster).len()
    }

    /// Returns the contiguous slice of element indices belonging to `cluster`
    /// (`[Clusters::begin(cluster), Clusters::end(cluster))`).
    ///
    /// # Panics
    /// Panics if `cluster >= self.num_clusters()`.
    #[inline]
    pub fn cluster_slice(&self, cluster: usize) -> &[usize] {
        let start = self.starts[cluster];
        let end = if cluster + 1 == self.starts.len() {
            self.elems_in_cluster.len()
        } else {
            self.starts[cluster + 1]
        };
        &self.elems_in_cluster[start..end]
    }

    /// Non-panicking lookup returning the slice of element indices for `cluster`, or
    /// `None` if `cluster >= self.num_clusters()`.
    #[inline]
    pub fn get_cluster(&self, cluster: usize) -> Option<&[usize]> {
        if cluster < self.starts.len() {
            Some(self.cluster_slice(cluster))
        } else {
            None
        }
    }

    /// Returns an iterator over element indices belonging to `cluster`.
    ///
    /// # Panics
    /// Panics if `cluster >= self.num_clusters()`.
    #[inline]
    pub fn iter_cluster(&self, cluster: usize) -> std::slice::Iter<'_, usize> {
        self.cluster_slice(cluster).iter()
    }

    /// Returns an iterator yielding each cluster's element index slice in cluster ID order.
    #[inline]
    pub fn iter(&self) -> ClustersIter<'_> {
        ClustersIter {
            clusters: self,
            index: 0,
        }
    }

    /// Returns a vector of length `self.num_elems()` mapping each input element index to
    /// its cluster ID (`0..self.num_clusters()`), or [`CLUSTER_NONE`] if unclustered
    /// (`Clusters::getClusterIds()`).
    #[inline]
    pub fn cluster_ids(&self) -> Vec<usize> {
        self.cluster_ids_with_none(CLUSTER_NONE)
    }

    /// Returns a vector of length `self.num_elems()` mapping each input element index to
    /// its cluster ID, using `no_cluster_value` for unclustered elements
    /// (`Clusters::getClusterIds(noClusterValue)`).
    pub fn cluster_ids_with_none(&self, no_cluster_value: usize) -> Vec<usize> {
        let mut cluster_ids = vec![no_cluster_value; self.num_elems];
        for (cluster_idx, elems) in self.iter().enumerate() {
            for &elem in elems {
                cluster_ids[elem] = cluster_idx;
            }
        }
        cluster_ids
    }

    /// Returns a vector of length `self.num_elems()` mapping each input element index to
    /// `Some(cluster_id)` or `None` if unclustered.
    pub fn cluster_ids_opt(&self) -> Vec<Option<usize>> {
        let mut cluster_ids = vec![None; self.num_elems];
        for (cluster_idx, elems) in self.iter().enumerate() {
            for &elem in elems {
                cluster_ids[elem] = Some(cluster_idx);
            }
        }
        cluster_ids
    }
}

/// Iterator over clusters in a [`ClusterInfo`](crate::cluster::ClusterInfo), yielding `&[usize]` per cluster.
#[derive(Debug, Clone)]
pub struct ClustersIter<'a> {
    clusters: &'a Clusters,
    index: usize,
}

impl<'a> Iterator for ClustersIter<'a> {
    type Item = &'a [usize];

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.index < self.clusters.num_clusters() {
            let slice = self.clusters.cluster_slice(self.index);
            self.index += 1;
            Some(slice)
        } else {
            None
        }
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let rem = self.clusters.num_clusters() - self.index;
        (rem, Some(rem))
    }
}

impl ExactSizeIterator for ClustersIter<'_> {}

impl<'a> IntoIterator for &'a Clusters {
    type Item = &'a [usize];
    type IntoIter = ClustersIter<'a>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn union_find_basic_join_same_different_and_clusters() {
        let mut uf = UnionFind::new(6);
        assert_eq!(uf.len(), 6);
        assert!(!uf.is_empty());
        assert_eq!(uf.num_clusters(), 6);
        assert!(uf.same(0, 0));
        assert!(uf.different(0, 1));

        uf.join(0, 1);
        assert_eq!(uf.num_clusters(), 5);
        assert!(uf.same(0, 1));
        assert!(!uf.different(0, 1));

        // Redundant join is a no-op
        uf.join(1, 0);
        assert_eq!(uf.num_clusters(), 5);

        uf.join(2, 3);
        uf.join(3, 4);
        assert_eq!(uf.num_clusters(), 3);
        assert!(uf.same(2, 4));
        assert!(uf.different(1, 2));

        let clusters = uf.get_clusters();
        assert_eq!(clusters.num_clusters(), 3);
        assert_eq!(clusters.num_elems(), 6);

        let collected: Vec<Vec<usize>> = clusters.iter().map(|s| s.to_vec()).collect();
        assert_eq!(collected, vec![vec![0, 1], vec![2, 3, 4], vec![5]]);

        assert_eq!(clusters.cluster_size(0), 2);
        assert_eq!(clusters.cluster_size(1), 3);
        assert_eq!(clusters.cluster_size(2), 1);
        assert_eq!(clusters.get_cluster(3), None);

        assert_eq!(clusters.cluster_ids(), vec![0, 0, 1, 1, 1, 2]);
        assert_eq!(
            clusters.cluster_ids_opt(),
            vec![Some(0), Some(0), Some(1), Some(1), Some(1), Some(2)]
        );
    }

    #[test]
    fn union_find_subset_clusters_with_unclustered_elements() {
        let mut uf = UnionFind::new(5);
        uf.join(1, 3);
        let clusters = uf.get_clusters_for(vec![1, 3, 4]);
        assert_eq!(clusters.num_clusters(), 2);
        assert_eq!(clusters.num_elems(), 5);
        assert_eq!(clusters.cluster_slice(0), &[1, 3]);
        assert_eq!(clusters.cluster_slice(1), &[4]);
        assert_eq!(
            clusters.cluster_ids(),
            vec![CLUSTER_NONE, 0, CLUSTER_NONE, 0, 1]
        );
        assert_eq!(clusters.cluster_ids_with_none(999), vec![999, 0, 999, 0, 1]);
        assert_eq!(
            clusters.cluster_ids_opt(),
            vec![None, Some(0), None, Some(0), Some(1)]
        );
    }

    #[test]
    fn union_find_empty_and_deep_chain() {
        let mut empty = UnionFind::new(0);
        assert!(empty.is_empty());
        assert_eq!(empty.num_clusters(), 0);
        let empty_clusters = empty.get_clusters();
        assert!(empty_clusters.is_empty());
        assert_eq!(empty_clusters.num_clusters(), 0);
        assert!(empty_clusters.cluster_ids().is_empty());

        const N: usize = 5_000;
        let mut uf = UnionFind::new(N);
        for i in 1..N {
            uf.join(i - 1, i);
        }
        assert_eq!(uf.num_clusters(), 1);
        let clusters = uf.get_clusters();
        assert_eq!(clusters.num_clusters(), 1);
        assert_eq!(clusters.cluster_size(0), N);
        assert_eq!(clusters.cluster_slice(0)[0], 0);
        assert_eq!(clusters.cluster_slice(0)[N - 1], N - 1);
    }
}
