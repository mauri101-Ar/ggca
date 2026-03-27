import pandas as pd

import ggca


def main():
    # AGREGADO #########################################################
    # Archivos obtenidos desde cbioportal:
    # Estudio: Breast Invasive Carcinoma (TCGA, Nature 2012)
    # Archivos descargados: data_mrna_agilent_microarray.txt y data_mirna.txt
    mrna_file_path = "brca_datasets/data_mrna_agilent_microarray.txt"
    gem_file_path = "brca_datasets/data_mirna.txt"

    mrna_df = pd.read_csv(mrna_file_path, sep="\t")
    gem_df = pd.read_csv(gem_file_path, sep="\t")

    # Eliminar la columna Entrez_Gene_Id de mrna_df si existe
    if "Entrez_Gene_Id" in mrna_df.columns:
        mrna_df = mrna_df.drop(columns=["Entrez_Gene_Id"])

    # Buscar muestras en comun
    common_columns = list(set(mrna_df.columns).intersection(set(gem_df.columns)))

    # Reordenar para que 'Hugo_Symbol' quede como la primera columna
    if "Hugo_Symbol" in common_columns:
        common_columns.remove("Hugo_Symbol")
        common_columns = ["Hugo_Symbol"] + common_columns

    # Dejar solo las columnas en común en ambos DataFrames
    mrna_df = mrna_df[common_columns]
    gem_df = gem_df[common_columns]

    # Eliminar filas con NA
    mrna_df = mrna_df.dropna()
    gem_df = gem_df.dropna()

    # Guardo agregando sufijo "_filtered" para no sobreescribir los archivos originales
    mrna_filtered_file_path = mrna_file_path.replace(".txt", "_filtered.txt")
    gem_filtered_file_path = gem_file_path.replace(".txt", "_filtered.txt")
    mrna_df.to_csv(mrna_filtered_file_path, sep="\t", index=False)
    gem_df.to_csv(gem_filtered_file_path, sep="\t", index=False)

    print(f"Proceso finalizado. Se mantuvieron {len(common_columns)-1} muestras en comun.")

    # ---------------------------------------------------------------------------------- #

    try:
        (result_combinations, _total_combinations_count, evaluated_combinations) = ggca.correlate(
            mrna_filtered_file_path,
            gem_filtered_file_path,
            correlation_method=ggca.CorrelationMethod.Pearson,
            correlation_threshold=0.5,
            sort_buf_size=2_000_000,
            adjustment_method=ggca.AdjustmentMethod.BenjaminiHochberg,
            is_all_vs_all=True,
            gem_contains_cpg=False,
            collect_gem_dataset=None,
            keep_top_n=None
        )

        print(f'Number of resulting combinations: {len(result_combinations)} of {evaluated_combinations} evaluated '
              f'combinations')
        # for combination in result_combinations:
        #     print(combination.gene, combination.gem, combination.correlation, combination.p_value,
        #           combination.adjusted_p_value)
        print("regulator", "target", "correlation", "p_value", "adjusted_p_value", sep="\t")
        for combination in result_combinations:
            print(combination.gem, combination.gene, combination.correlation, combination.p_value,
                  combination.adjusted_p_value, sep="\t")
    except ggca.GGCADiffSamplesLength as ex:
        print('Raised GGCADiffSamplesLength:', ex)
    except ggca.GGCADiffSamples as ex:
        print('Raised GGCADiffSamples:', ex)
    except ggca.InvalidCorrelationMethod as ex:
        print('Raised InvalidCorrelationMethod:', ex)
    except ggca.InvalidAdjustmentMethod as ex:
        print('Raised InvalidAdjustmentMethod:', ex)
    except ggca.GGCAError as ex:
        print('Raised GGCAError:', ex)


if __name__ == '__main__':
    main()
